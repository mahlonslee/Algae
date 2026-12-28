"""The reference catalog: which published algal genomes to compare bins with, and
getting them into the database.

* `catalog` asks NCBI Datasets (REST API v2, no extra program needed) for every
  genome assembly under a list of algal groups, and picks one assembly per species:
  RefSeq reference or representative first, then the most complete assembly
  level, then the longest contig N50. Unnamed isolates ("Chlorella sp. A99") are
  each kept, since they may be different species.
* `fetch` downloads each chosen genome (NCBI Datasets zip, genomic FASTA only),
  sketches it and deletes the download, several at a time. It can be stopped and
  started again: genomes already sketched are skipped, and a failed download is
  tried again next time.
* `extend` adds listed assemblies to the catalog on top of the one per species name:
  the packaged list holds one representative per 95% ANI group of the Cyanidiales,
  where one NCBI species name covers several species. A second packaged list,
  `named-species`, does the same for other names, such as Micromonas commoda.
* `add` sketches local FASTA files: genomes that are not in NCBI, such as JGI
  PhycoCosm assemblies or the Tara Oceans eukaryotic MAGs.

NCBI cannot be reached from the cloud build machine, so the NCBI part is covered
by tests against a stand-in server that answers like the API.
"""

from __future__ import annotations

import concurrent.futures as cf
import http.client
import json
import os
import re
import shutil
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path

from .db import misnamed, read_tsv, right_name, safe_name, sketch_dir, sketch_path, write_tsv
from .kmers import DEFAULT_K, DEFAULT_SCALED, Sketch, is_fasta_name, sketch_fasta

API = "https://api.ncbi.nlm.nih.gov/datasets/v2"

# Photosynthetic eukaryote lineages, most specific first: a genome found under two of
# them (a diatom is also an ochrophyte) gets the first group's name.
DEFAULT_TAXA = [
    "Chlorophyta", "Prasinodermophyta",
    "Zygnematophyceae", "Charophyceae", "Coleochaetophyceae", "Klebsormidiophyceae",
    "Chlorokybophyceae", "Mesostigmatophyceae",
    "Rhodophyta", "Glaucocystophyceae",
    "Bacillariophyta", "Eustigmatophyceae", "Ochrophyta",
    "Haptophyta", "Cryptophyceae", "Dinophyceae",
    "Euglenida", "Chlorarachniophyceae",
]

CATALOG_COLUMNS = ["id", "organism", "taxid", "group", "level", "refseq_category", "bp", "contig_n50",
                   "release_date", "assembly_name", "atypical", "source", "species_key", "chosen",
                   "atypical_reasons"]       # appended: NCBI's atypical warnings, e.g. "contaminated"
LEVELS = {"Complete Genome": 4, "Chromosome": 3, "Scaffold": 2, "Contig": 1}
REFSEQ_CATEGORY = {"reference genome": 2, "representative genome": 1}
_CAMEL = re.compile(r"(?<!^)(?=[A-Z])")
UNNAMED = {"sp.", "sp", "spp.", "cf.", "aff.", "nr.", "gen.", "uncultured", "environmental"}


class FetchError(RuntimeError):
    pass


class _Incomplete(Exception):
    """A download that ended before the whole file arrived: worth another try."""


def snake(obj):
    """NCBI's JSON uses camelCase in some clients and snake_case in others: accept both."""
    if isinstance(obj, dict):
        return {_CAMEL.sub("_", k).lower(): snake(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [snake(v) for v in obj]
    return obj


class _RateLimit:
    """One limiter for every request this process sends to NCBI Datasets, whatever the thread.
    NCBI allows 3 requests a second without an API key and 10 with one; we stay below both."""

    def __init__(self):
        self._lock = threading.Lock()
        self._next = 0.0

    def wait(self, api_key: str | None) -> None:
        gap = 0.125 if api_key else 0.4
        with self._lock:
            now = time.monotonic()
            start = max(now, self._next)
            self._next = start + gap
        if start > now:
            time.sleep(start - now)


RATE = _RateLimit()


def _retry_after(exc: urllib.error.HTTPError, default: float) -> float:
    try:
        return min(300.0, max(default, float(exc.headers.get("Retry-After") or 0)))
    except (TypeError, ValueError):
        return default


def _headers(api_key: str | None) -> dict:
    h = {"Accept": "application/json", "User-Agent": "genome_ani/0.1 (algal genome catalog)"}
    if api_key:
        h["api-key"] = api_key
    return h


def _get_json(url: str, api_key: str | None, retries: int = 4, timeout: float = 120) -> dict:
    last = None
    for attempt in range(retries + 1):
        wait = min(60, 2 ** attempt)
        try:
            RATE.wait(api_key)
            req = urllib.request.Request(url, headers=_headers(api_key))
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            if exc.code in (400, 404):   # unknown or ambiguous taxon name
                return {}
            if exc.code not in (429, 500, 502, 503, 504):
                raise FetchError(f"{url}: HTTP {exc.code}") from None
            last = exc
            wait = _retry_after(exc, wait)
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
            last = exc
        time.sleep(wait)
    raise FetchError(f"{url}: {last}")


def species_key(organism: str, strain: str = "") -> str:
    """The species an assembly belongs to: "Genus species" for a named species; the whole
    name (and strain) for an unnamed isolate, which may be a species of its own."""
    words = organism.split()
    if len(words) >= 2 and words[0].lower() not in UNNAMED and words[1].lower() not in UNNAMED \
            and words[1][:1].islower():
        return f"{words[0]} {words[1]}"
    return " ".join(organism.split() + ([strain] if strain and strain not in organism else []))


def no_species_name(key: str) -> bool:
    """True for a name that says no more than the genus or a higher group ("Trebouxia sp.",
    "uncultured Bathycoccus", "Trebouxiophyceae sp.") and carries no strain or isolate. Such
    assemblies can be different species, so the one-per-species rule must not merge them."""
    words = [w for w in key.split() if w.lower() not in UNNAMED]
    return len(words) <= 1


def report_row(rep: dict, group: str) -> dict:
    rep = snake(rep)
    info = rep.get("assembly_info") or {}
    stats = rep.get("assembly_stats") or {}
    org = rep.get("organism") or {}
    infra = org.get("infraspecific_names") or {}
    strain = infra.get("strain") or infra.get("isolate") or ""
    name = org.get("organism_name") or ""
    acc = rep.get("current_accession") or rep.get("accession") or ""
    atyp = (info.get("atypical") or {}).get("is_atypical")
    warn = (info.get("atypical") or {}).get("warnings") or []
    taxid = org.get("tax_id", "")
    fix = right_name(acc, name)
    if fix:
        name, taxid, group = fix["organism"], fix["taxid"], fix["group"]
    return {
        "id": acc, "organism": name, "taxid": taxid, "group": group,
        "level": info.get("assembly_level", ""), "refseq_category": info.get("refseq_category", ""),
        "bp": int(float(stats.get("total_sequence_length") or 0)),
        "contig_n50": int(float(stats.get("contig_n50") or 0)),
        "release_date": info.get("release_date", ""), "assembly_name": info.get("assembly_name", ""),
        "atypical": "yes" if atyp else "",
        "atypical_reasons": "; ".join(str(w) for w in warn) if atyp else "",
        "source": "NCBI " + ("RefSeq" if acc.startswith("GCF_") else "GenBank"),
        "species_key": species_key(name, strain),
        "_paired": ((info.get("paired_assembly") or {}).get("accession") or ""),
    }


def ncbi_flags(db: Path) -> dict:
    """Accession -> NCBI's flag for assemblies NCBI marks atypical (its warnings, such as
    "contaminated", when the catalog recorded them; else "atypical"), and "misnamed at NCBI as
    ..." for those in the packaged list of misnamed assemblies. Read from the db's
    catalog_all.tsv, or catalog.tsv; empty when the db has no catalog (local genomes)."""
    for name in ("catalog_all.tsv", "catalog.tsv"):
        p = Path(db) / name
        if p.exists():
            out = {}
            for r in read_tsv(p):
                if (r.get("atypical") or "").strip().lower() == "yes":
                    out[r.get("id", "")] = (r.get("atypical_reasons") or "").strip() or "atypical"
                e = misnamed().get((r.get("id") or "").split(".")[0])
                if e and (r.get("organism") or "").startswith((e["ncbi_organism"], e["organism"])):
                    old = out.get(r["id"])
                    out[r["id"]] = f"misnamed at NCBI as {e['ncbi_organism']}" + (f"; {old}" if old else "")
            return out
    return {}


def genus_of(organism: str) -> str:
    """The genus in an NCBI name: "Micromonas commoda" and "uncultured Micromonas" both give
    Micromonas. Empty when the name has none."""
    words = [w for w in organism.replace("[", "").replace("]", "").split() if w.lower() not in UNNAMED]
    return words[0] if words and words[0][:1].isupper() else ""


def genus_left_out(db: Path) -> dict[str, int]:
    """Genus -> number of assemblies the catalog lists but the database does not hold, so no bin
    was compared with them. A GenBank copy of a listed RefSeq assembly is not counted: it is the
    same sequence. Empty when the db has no catalog_all.tsv."""
    p = Path(db) / "catalog_all.tsv"
    out: dict[str, int] = {}
    if p.exists():
        for r in read_tsv(p):
            why = r.get("chosen") or ""
            genus = genus_of(r.get("organism") or "")
            if genus and why.startswith("no:") and not why.startswith("no: RefSeq copy"):
                out[genus] = out.get(genus, 0) + 1
    return out


def query_taxon(taxon: str, api_key: str | None = None, api: str = API, exclude_atypical: bool = False,
                page_size: int = 1000, progress=None) -> list[dict]:
    """Every assembly report under one taxon (name or taxid)."""
    out, token = [], ""
    while True:
        q = {"filters.assembly_source": "all", "page_size": str(page_size)}
        if exclude_atypical:
            q["filters.exclude_atypical"] = "true"
        if token:
            q["page_token"] = token
        url = f"{api}/genome/taxon/{urllib.parse.quote(taxon, safe='')}/dataset_report?" + urllib.parse.urlencode(q)
        data = snake(_get_json(url, api_key))
        reps = data.get("reports") or []
        out.extend(reps)
        if progress:
            progress(taxon, len(out), data.get("total_count"))
        token = data.get("next_page_token") or ""
        if not token or not reps:
            return out


def _rank(r: dict) -> tuple:
    return (REFSEQ_CATEGORY.get(r["refseq_category"], 0), r["id"].startswith("GCF_"),
            LEVELS.get(r["level"], 0), r["contig_n50"], r["release_date"], r["id"])


def choose(rows: list[dict], *, per_species: bool = True, max_gb: float = 0.0) -> list[dict]:
    """Mark the assemblies to download (chosen = yes); returns the chosen ones."""
    have = {r["id"] for r in rows}
    seen = set()
    uniq = []
    for r in rows:
        if r["id"] in seen:
            continue
        seen.add(r["id"])
        # a GenBank assembly whose RefSeq copy is also listed: the same sequence
        if r["id"].startswith("GCA_") and r.get("_paired", "").startswith("GCF_") and r["_paired"] in have:
            r["chosen"] = "no: RefSeq copy listed"
            continue
        if max_gb and r["bp"] > max_gb * 1e9:
            r["chosen"] = f"no: larger than {max_gb:g} Gb"
            continue
        uniq.append(r)
    if not per_species:
        for r in uniq:
            r["chosen"] = "yes"
        return uniq
    best: dict[str, dict] = {}
    for r in uniq:
        k = r["species_key"].lower()
        if no_species_name(r["species_key"]):
            k = f"{k}\t{r['id']}"     # kept one by one; group them by 95% ANI after fetching
        if k not in best or _rank(r) > _rank(best[k]):
            best[k] = r
    keep = {id(r) for r in best.values()}
    for r in uniq:
        if id(r) in keep:
            r["chosen"] = "yes: no species name" if no_species_name(r["species_key"]) else "yes"
        else:
            r["chosen"] = f"no: another assembly of {r['species_key']}"
    return [r for r in uniq if id(r) in keep]


def build_catalog(db: Path, taxa: list[str], *, api_key: str | None = None, api: str = API,
                  per_species: bool = True, exclude_atypical: bool = False, max_gb: float = 0.0,
                  progress=None) -> dict:
    db = Path(db)
    db.mkdir(parents=True, exist_ok=True)
    rows, by_taxon, missing = [], {}, []
    seen = set()
    for t in taxa:
        reps = query_taxon(t, api_key, api, exclude_atypical, progress=progress)
        if not reps:
            missing.append(t)
        n = 0
        for rep in reps:
            r = report_row(rep, t)
            if r["id"] and r["id"] not in seen:   # first (most specific) group wins
                seen.add(r["id"])
                rows.append(r)
                n += 1
        by_taxon[t] = n
    chosen = choose(rows, per_species=per_species, max_gb=max_gb)
    chosen.sort(key=lambda r: (r["group"], r["organism"], r["id"]))
    rows.sort(key=lambda r: (r["group"], r["organism"], r["id"]))
    write_tsv(db / "catalog_all.tsv", CATALOG_COLUMNS, rows)
    write_tsv(db / "catalog.tsv", CATALOG_COLUMNS, chosen)
    groups: dict[str, list] = {}
    for r in chosen:
        g = groups.setdefault(r["group"], [0, 0])
        g[0] += 1
        g[1] += r["bp"]
    summary = {"assemblies": len(rows), "chosen": len(chosen), "chosen_gb": round(sum(r["bp"] for r in chosen) / 1e9, 2),
               "by_taxon": by_taxon, "taxa_not_found": missing,
               "groups": {g: {"genomes": v[0], "gb": round(v[1] / 1e9, 2)} for g, v in sorted(groups.items())}}
    (db / "catalog.json").write_text(json.dumps({**summary, "taxa": taxa, "per_species": per_species,
                                                 "created": time.strftime("%Y-%m-%d %H:%M:%S")}, indent=1),
                                     encoding="utf-8")
    return summary


# --------------------------------------------------------------------------- extend

CYANIDIALES_REPS = Path(__file__).parent / "data" / "cyanidiales_95ani_reps.tsv"
NAMED_SPECIES_REPS = Path(__file__).parent / "data" / "named_species_95ani_reps.tsv"
PACKAGED_LISTS = {"default": CYANIDIALES_REPS, "named-species": NAMED_SPECIES_REPS}
_ASSEMBLY = re.compile(r"^GC[AF]_(\d+)(?:\.\d+)?$")


def read_accession_list(path: Path) -> list[dict]:
    """A list of assemblies to add: TSV with a column `accession` and, optionally,
    `organism` (the name to file the genome under), `ani_group`, `group` (its algal group)
    and `note`.
    Lines starting with # are comments."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        lines = [ln for ln in fh.read().splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines or "accession" not in [c.strip() for c in lines[0].split("\t")]:
        raise ValueError(f"{path}: no 'accession' column (tab-separated, with a header line)")
    cols = [c.strip() for c in lines[0].split("\t")]
    out = []
    for ln in lines[1:]:
        r = dict(zip(cols, (v.strip() for v in ln.split("\t"))))
        if r.get("accession"):
            out.append(r)
    return out


def _same_assembly(acc: str) -> str:
    """What is the same for one assembly's versions and its GenBank and RefSeq copies:
    GCA_000091205.1, GCA_000091205.2 and GCF_000091205.1 all give 000091205."""
    m = _ASSEMBLY.match(acc.strip())
    return m.group(1) if m else acc.strip()


def _accession_reports(accessions: list[str], api_key: str | None, api: str) -> list[dict]:
    """The assembly reports of a list of accessions, in one request (more only if NCBI pages the answer)."""
    out, token = [], ""
    while True:
        q = {"page_size": "1000"}
        if token:
            q["page_token"] = token
        url = (f"{api}/genome/accession/{urllib.parse.quote(','.join(accessions), safe='')}/dataset_report?"
               + urllib.parse.urlencode(q))
        data = snake(_get_json(url, api_key))
        reps = data.get("reports") or []
        out.extend(reps)
        token = data.get("next_page_token") or ""
        if not token or not reps:
            return out
        time.sleep(0.25 if api_key else 0.4)


def _bp(r: dict) -> int:
    return int(float(r.get("bp") or 0))


def extend_catalog(db: Path, lists: list[Path] | None = None, *, group: str = "Rhodophyta",
                   api_key: str | None = None, api: str = API) -> dict:
    """Add listed assemblies to catalog.tsv, on top of the one per species name.

    An assembly already in the catalog (the same accession, another version of it, or its
    RefSeq or GenBank copy) is left as it is, name included: its sketch already carries that
    name. Others are taken from catalog_all.tsv; NCBI is asked, once, only for accessions
    that are in neither file. Running it again adds nothing. Assemblies NCBI misnames
    (data/misnamed_assemblies.tsv) get their right name in both files."""
    db = Path(db)
    if not (db / "catalog.tsv").exists():
        raise ValueError(f"no catalog.tsv in {db}: run the catalog command first")
    listed, seen = [], set()
    for f in (lists or [CYANIDIALES_REPS]):
        for e in read_accession_list(Path(f)):
            if e["accession"] not in seen:
                seen.add(e["accession"])
                listed.append(e)
    catalog = read_tsv(db / "catalog.tsv")
    has_all = (db / "catalog_all.tsv").exists()
    everything = read_tsv(db / "catalog_all.tsv") if has_all else []
    renamed = _rename_misnamed(catalog) + _rename_misnamed(everything)
    in_catalog: dict[str, dict] = {}
    for r in catalog:
        in_catalog.setdefault(_same_assembly(r["id"]), r)
    in_all: dict[str, list[dict]] = {}
    for r in everything:
        in_all.setdefault(_same_assembly(r["id"]), []).append(r)

    def pick(rows: list[dict], acc: str) -> dict:
        # the listed accession itself, else another version of it, else its RefSeq or GenBank copy
        return max(rows, key=lambda r: (r["id"] == acc, r["id"][:4] == acc[:4], r["id"]))

    def reason(e: dict) -> str:
        return "yes: extend" + (f" (95% ANI group {e['ani_group']})" if e.get("ani_group") else "")

    present, added, pending, unknown = [], [], [], []

    def add(e: dict, row: dict) -> None:
        row = dict(row)
        row["organism"] = e.get("organism") or row.get("organism", "")
        row["group"] = e.get("group") or row.get("group") or group
        row["chosen"] = reason(e)
        catalog.append(row)
        in_catalog[_same_assembly(row["id"])] = row
        added.append(row)

    for e in listed:
        key = _same_assembly(e["accession"])
        if key in in_catalog:
            present.append((e, in_catalog[key]))
        elif key in in_all:
            add(e, pick(in_all[key], e["accession"]))
        else:
            pending.append(e)
    asked = [e["accession"] for e in pending if _same_assembly(e["accession"]) not in in_catalog]
    if asked:
        found: dict[str, list[dict]] = {}
        for rep in _accession_reports(asked, api_key, api):
            r = report_row(rep, group)
            if r["id"]:
                found.setdefault(_same_assembly(r["id"]), []).append(r)
        for e in pending:
            key = _same_assembly(e["accession"])
            if key in in_catalog:          # listed twice (two versions, or both copies)
                present.append((e, in_catalog[key]))
            elif key in found:
                add(e, pick(found[key], e["accession"]))
            else:
                unknown.append(e["accession"])
    if added or renamed:
        by_id = {r["id"]: r for r in everything}
        for r in added:
            if r["id"] in by_id:
                by_id[r["id"]].update(organism=r["organism"], chosen=r["chosen"])
            else:
                everything.append(r)
        order = lambda r: (r["group"], r["organism"], r["id"])   # noqa: E731
        catalog.sort(key=order)
        if has_all:
            everything.sort(key=order)
            write_tsv(db / "catalog_all.tsv", CATALOG_COLUMNS, everything)
        write_tsv(db / "catalog.tsv", CATALOG_COLUMNS, catalog)
        _update_summary(db, catalog, len(everything) if has_all else None, [r["id"] for r in added])
    return {"listed": len(listed), "present": present, "added": added, "unknown": unknown,
            "added_gb": round(sum(_bp(r) for r in added) / 1e9, 3), "asked_ncbi": asked}


def _rename_misnamed(rows: list[dict]) -> int:
    """Give the assemblies NCBI misnames their right name in rows; returns how many were changed."""
    n = 0
    for r in rows:
        e = right_name(r["id"], r.get("organism", ""))
        if e:
            r.update(organism=e["organism"], taxid=e["taxid"], group=e["group"], species_key=species_key(e["organism"]))
            n += 1
    return n


def _update_summary(db: Path, catalog: list[dict], n_all: int | None, added_ids: list[str]) -> None:
    path = db / "catalog.json"
    try:
        summary = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        summary = {}
    groups: dict[str, list] = {}
    for r in catalog:
        g = groups.setdefault(r["group"], [0, 0])
        g[0] += 1
        g[1] += _bp(r)
    summary["chosen"] = len(catalog)
    summary["chosen_gb"] = round(sum(_bp(r) for r in catalog) / 1e9, 2)
    summary["groups"] = {g: {"genomes": v[0], "gb": round(v[1] / 1e9, 2)} for g, v in sorted(groups.items())}
    if n_all is not None:
        summary["assemblies"] = n_all
    summary["extended"] = sorted(set(summary.get("extended") or []) | set(added_ids))
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(summary, indent=1), encoding="utf-8")
    tmp.replace(path)


# --------------------------------------------------------------------------- fetch

def download_genome(acc: str, dest: Path, *, api_key: str | None = None, api: str = API,
                    retries: int = 4, timeout: float = 300) -> Path:
    """Download one assembly's genomic FASTA as an NCBI Datasets zip to dest."""
    url = (f"{api}/genome/accession/{urllib.parse.quote(acc, safe='')}/download?"
           + urllib.parse.urlencode({"include_annotation_type": "GENOME_FASTA"}))
    part = dest.with_name(dest.name + ".part")
    last = None
    for attempt in range(retries + 1):
        wait = min(120, 5 * 2 ** attempt)
        try:
            RATE.wait(api_key)
            req = urllib.request.Request(url, headers={**_headers(api_key), "Accept": "application/zip"})
            with urllib.request.urlopen(req, timeout=timeout) as r, open(part, "wb") as fh:
                shutil.copyfileobj(r, fh, 1 << 20)
            if not zipfile.is_zipfile(part):
                # most often a transfer cut short (urllib does not raise when a stream ends
                # early), so it is tried again like a network error
                raise _Incomplete(f"{acc}: the download is not a complete zip file")
            with zipfile.ZipFile(part) as zf:
                if not any(is_fasta_name(i.filename) for i in zf.infolist()):
                    raise FetchError(f"{acc}: no genome FASTA in the download (suppressed or withdrawn?)")
            os.replace(part, dest)
            return dest
        except urllib.error.HTTPError as exc:
            last = exc
            if exc.code not in (429, 500, 502, 503, 504):
                break
            wait = _retry_after(exc, wait)
        except FetchError as exc:
            last = exc
            break
        except (urllib.error.URLError, TimeoutError, OSError, zipfile.BadZipFile, _Incomplete,
                http.client.HTTPException) as exc:
            last = exc
        time.sleep(wait)
    try:
        part.unlink()
    except OSError:
        pass
    raise FetchError(f"{acc}: download failed: {last}")


def _sketch_job(task):
    src, out, name, k, scaled, meta = task
    sk = sketch_fasta(src, name, k=k, scaled=scaled, meta=meta)
    sk.write(out)
    return name, sk.meta.get("bp", 0), len(sk)


def _pool_size(threads: int) -> int:
    threads = max(1, int(threads))
    return min(threads, 60) if sys.platform == "win32" else threads


def _meta(row: dict) -> dict:
    return {k: row.get(k, "") for k in ("organism", "taxid", "group", "level", "source", "assembly_name",
                                        "refseq_category", "release_date")}


def fetch(db: Path, *, threads: int = 4, downloads: int = 3, api_key: str | None = None, api: str = API,
          k: int = DEFAULT_K, scaled: int = DEFAULT_SCALED, keep_downloads: Path | None = None,
          limit: int = 0, max_sketch_gb: float = 15.0, download_dir: Path | None = None, log=print) -> dict:
    """Download and sketch every genome of catalog.tsv not sketched yet.

    Zips go to `keep_downloads` (kept), else `download_dir` (a scratch folder, such as the
    PC's X: drive; deleted once sketched), else db/downloads (deleted once sketched)."""
    db = Path(db)
    rows = read_tsv(db / "catalog.tsv")
    sketch_dir(db).mkdir(parents=True, exist_ok=True)
    dl_dir = Path(keep_downloads) if keep_downloads else Path(download_dir) if download_dir else db / "downloads"
    dl_dir.mkdir(parents=True, exist_ok=True)
    todo = [r for r in rows if not sketch_path(db, r["id"]).exists()]
    n_todo = len(todo)
    if limit:
        todo = todo[:limit]
    done, failed = 0, []
    t0 = time.time()
    log(f"{len(rows)} genomes in the catalog, {len(rows) - n_todo} already sketched, "
        f"{len(todo)} to fetch now ({sum(int(float(r.get('bp') or 0)) for r in todo) / 1e9:.1f} Gb)")
    if not todo:
        return {"fetched": 0, "failed": []}
    import multiprocessing as mp
    from concurrent.futures.process import BrokenProcessPool
    workers = _pool_size(threads)
    budget = max_sketch_gb * 1e9      # genome bp being sketched at once: RAM is about 0.35 GB per Gb

    def new_pool():
        return cf.ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn"))

    def bp_of(r):
        return int(float(r.get("bp") or 0))

    def fail(r, step, err):
        failed.append({"id": r["id"], "organism": r["organism"], "step": step, "error": str(err)})
        log(f"  FAILED {step} {r['id']} {r['organism']}: {err}")
        # written as it goes, so a crash or Ctrl+C still leaves the list
        write_tsv(db / "fetch_failures.tsv", ["id", "organism", "step", "error"], failed)

    dl = cf.ThreadPoolExecutor(max(1, downloads))
    pool = new_pool()
    queue = list(todo)
    dls: dict = {}       # download future -> catalog row
    ready: list = []     # (row, zip) downloaded, waiting for a worker
    sks: dict = {}       # sketch future -> (row, zip)
    try:
        while queue or dls or ready or sks:
            while queue and len(dls) < max(1, downloads) and len(dls) + len(ready) + len(sks) < workers + downloads:
                r = queue.pop(0)
                dest = dl_dir / (safe_name(r["id"]) + ".zip")
                if dest.exists() and zipfile.is_zipfile(dest):
                    f = cf.Future()
                    f.set_result(dest)
                else:
                    f = dl.submit(download_genome, r["id"], dest, api_key=api_key, api=api)
                dls[f] = r
            # start sketches while workers are free and the genomes in flight fit the RAM budget
            # (a genome bigger than the budget runs alone)
            while ready and len(sks) < workers:
                in_flight = sum(bp_of(x[0]) for x in sks.values())
                r, path = ready[0]
                if sks and in_flight + bp_of(r) > budget:
                    break
                ready.pop(0)
                task = (path, sketch_path(db, r["id"]), r["id"], k, scaled, _meta(r) | {"bp_catalog": r.get("bp", "")})
                try:
                    sks[pool.submit(_sketch_job, task)] = (r, path)
                except BrokenProcessPool:
                    ready.insert(0, (r, path))
                    pool = _restart(pool, new_pool, sks, fail)
            finished, _ = cf.wait(list(dls) + list(sks), return_when=cf.FIRST_COMPLETED)
            for f in finished:
                if f in dls:
                    r = dls.pop(f)
                    try:
                        ready.append((r, f.result()))
                    except Exception as exc:
                        fail(r, "download", exc)
                elif f in sks:
                    r, path = sks.pop(f)
                    try:
                        _, bp, n = f.result()
                    except BrokenProcessPool:
                        fail(r, "sketch", "the sketching process died (out of memory?); try it alone with "
                                          "--threads 1, or leave it out with --max-genome-gb")
                        pool = _restart(pool, new_pool, sks, fail)
                        continue
                    except Exception as exc:
                        fail(r, "sketch", exc)
                        _remove(path, None)      # a broken zip is downloaded again next time
                        continue
                    done += 1
                    if not keep_downloads:
                        _remove(path, None)
                    el = time.time() - t0
                    log(f"  {done}/{len(todo)} {r['id']} {r['organism']}: {bp / 1e6:.1f} Mb, {n} k-mers "
                        f"({el / 60:.0f} min so far)")
    finally:
        dl.shutdown(wait=False, cancel_futures=True)
        pool.shutdown(wait=False, cancel_futures=True)
        write_tsv(db / "fetch_failures.tsv", ["id", "organism", "step", "error"], failed)
    return {"fetched": done, "failed": failed}


def _restart(pool, new_pool, sks: dict, fail):
    """A worker died, which breaks the whole process pool: the other genomes in flight are
    marked failed (tried again on the next run) and a fresh pool takes over."""
    for f, (r, _) in list(sks.items()):
        sks.pop(f)
        fail(r, "sketch", "stopped when another sketching process died; run fetch again")
    pool.shutdown(wait=False, cancel_futures=True)
    return new_pool()


def _remove(path: Path, keep: Path | None) -> None:
    if keep:
        return
    try:
        Path(path).unlink()
    except OSError:
        pass


# --------------------------------------------------------------------------- add local genomes

def find_fasta(paths) -> list[Path]:
    out = []
    for p in paths:
        p = Path(p)
        if p.is_dir():
            out.extend(sorted(f for f in p.iterdir() if f.is_file() and is_fasta_name(f.name)))
        elif p.is_file():
            out.append(p)
        else:
            raise FileNotFoundError(f"{p} does not exist")
    return out


def add_local(db: Path, fastas: list[Path], *, table: Path | None = None, group: str = "", source: str = "local",
              threads: int = 4, k: int = DEFAULT_K, scaled: int = DEFAULT_SCALED, replace: bool = False,
              log=print) -> dict:
    """Sketch local genome FASTA files (one genome per file) into the database.

    `table` is an optional TSV with columns path (or file), id, organism, group, source;
    files not in it are named after the file."""
    db = Path(db)
    sketch_dir(db).mkdir(parents=True, exist_ok=True)
    info: dict[str, dict] = {}
    if table:
        for r in read_tsv(Path(table)):
            p = r.get("path") or r.get("file") or ""
            if p:
                info[Path(p).name] = r
    tasks, skipped = [], 0
    ids = set()
    for f in fastas:
        r = info.get(f.name, {})
        stem = f.name[:-3] if f.name.lower().endswith(".gz") else f.name
        gid = r.get("id") or stem.rsplit(".", 1)[0]
        if gid in ids:
            raise ValueError(f"two genomes named {gid}; give them ids in --table")
        ids.add(gid)
        out = sketch_path(db, gid)
        if out.exists() and not replace:
            skipped += 1
            continue
        meta = {"organism": r.get("organism") or gid, "group": r.get("group") or group,
                "source": r.get("source") or source, "level": r.get("level", ""), "file": str(f)}
        tasks.append((f, out, gid, k, scaled, meta))
    done, failed = 0, []
    if tasks:
        import multiprocessing as mp
        with cf.ProcessPoolExecutor(_pool_size(min(threads, len(tasks))), mp_context=mp.get_context("spawn")) as pool:
            futs = {pool.submit(_sketch_job, t): t for t in tasks}
            for f in cf.as_completed(futs):
                t = futs[f]
                try:
                    _, bp, n = f.result()
                    done += 1
                    log(f"  {t[2]}: {bp / 1e6:.1f} Mb, {n} k-mers")
                except Exception as exc:
                    failed.append({"id": t[2], "file": str(t[0]), "error": str(exc)})
                    log(f"  FAILED {t[2]} ({t[0]}): {exc}")
    return {"added": done, "skipped_existing": skipped, "failed": failed}


def check_sketches(db: Path) -> list[str]:
    """Problems with the sketch files (unreadable, mixed k or scale)."""
    probs, ks, scales = [], set(), set()
    for f in sorted(sketch_dir(db).glob("*.gsk")):
        try:
            h = Sketch.read_header(f)
            ks.add(h["k"])
            scales.add(h["scaled"])
        except Exception as exc:
            probs.append(f"{f.name}: {exc}")
    if len(ks) > 1:
        probs.append(f"sketches with different k: {sorted(ks)}")
    if len(scales) > 1:
        probs.append(f"sketches at different scales: {sorted(scales)}; sketch all genomes the same way")
    return probs
