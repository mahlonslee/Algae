"""Build the reduced reference protein database that euk_qc's DIAMOND step uses.

`python -m euk_qc build-db --out D:\\Algae_Data\\db --diamond C:\\bio\\bin\\diamond.exe`

What goes in (plan, research/algae-adaptation-plan.md: "EukProt plus RefSeq
algae, protists, and representative plants, animals, fungi and bacteria,
10 to 30 GB"):

* RefSeq annotated assemblies, chosen from NCBI's assembly_summary_refseq.txt
  by the rules in DEFAULT_RULES: every alga and protist (one per species), and
  one representative per family / order / class elsewhere, with a finer net
  over the likely hosts (corals, sponges, lichen fungi) and over
  cyanobacteria, whose proteins look most like plastid ones. Each protein
  takes its assembly's NCBI taxid.
* RefSeq release plastid and mitochondrion proteins. Every one of these is
  written to organelle_subjects.tsv, which euk_qc reads with
  --organelle-subjects.
* EukProt v3 protein sets for the lineages RefSeq barely covers. Animal,
  fungal and land-plant sets are left out (RefSeq covers them), and so is a
  set whose species RefSeq already gave. Taxids come from the species name.
* NCBI taxdump, used both by DIAMOND makedb (so hits carry staxids) and by
  euk_qc --taxdump. Both must be the same copy, so it is written to
  <out>/taxdump.

Pure standard library, so it runs on native Windows. Every download is
resumable and every step is skipped when its output is already there, so
rerunning the same command after an interruption carries on.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import gzip
import http.client
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.request
import zlib
from dataclasses import dataclass, field
from pathlib import Path

from .params import MISLABELLED_EUKPROT_SETS

NCBI = "https://ftp.ncbi.nlm.nih.gov"
EUKPROT_PROTEINS = "https://ndownloader.figshare.com/files/34434377"   # EukProt_proteins.v03.2021_11_22.tgz, 5.5 GB
EUKPROT_METADATA = "https://ndownloader.figshare.com/files/34436246"   # EukProt_included_data_sets.v03.2021_11_22.txt
EUKPROT_PROTEINS_SIZE = 5489204013

EUKARYOTA, METAZOA, FUNGI, EMBRYOPHYTA = 2759, 33208, 4751, 3193

# First matching rule wins. Within a rule, assemblies are grouped by their
# ancestor at rank `per` (or the nearest higher rank when the lineage has no such
# rank) and the best of each group is taken.
DEFAULT_RULES = [
    {"name": "algae_protists", "clades": [EUKARYOTA], "exclude": [METAZOA, FUNGI, EMBRYOPHYTA],
     "per": "species"},
    {"name": "land_plants", "clades": [EMBRYOPHYTA], "per": "family"},
    {"name": "lichen_fungi", "clades": [147547, 147545], "per": "genus"},   # Lecanoromycetes, Eurotiomycetes
    {"name": "fungi", "clades": [FUNGI], "per": "order"},
    {"name": "coral_sponge_hosts", "clades": [6073, 6040], "per": "genus"},  # Cnidaria, Porifera
    {"name": "vertebrates", "clades": [7742], "per": "class"},
    {"name": "animals", "clades": [METAZOA], "per": "order"},
    {"name": "cyanobacteria", "clades": [1117], "per": "genus"},
    {"name": "bacteria", "clades": [2], "per": "family"},
    {"name": "archaea", "clades": [2157], "per": "family"},
]
ORGANELLE_DIVISIONS = {"plastid": "plastid", "mitochondrion": "mitochondrion"}
VIRUSES = 10239
# Viruses come from the RefSeq release viral division, not from per-assembly
# files: most viral RefSeq assemblies have no *_protein.faa.gz under genomes/all.


def missing_tolerated(n_missing: int, n_picks: int) -> bool:
    """A handful of assemblies without a downloadable protein file (withdrawn
    or never annotated) cannot block the build; more than that looks like an
    outage. Same rule as genome_ani: at most 10, or 2% of the picks."""
    return n_missing <= max(10, int(0.02 * n_picks))
EUKPROT_SKIP_CLADES = ("Metazoa", "Fungi", "Embryophyta")

GROUP_RANKS = ["species", "genus", "family", "order", "class", "phylum", "kingdom", "superkingdom", "domain"]
_LEVEL = {"complete genome": 0, "chromosome": 1, "scaffold": 2, "contig": 3}


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


# --------------------------------------------------------------------------- downloads

def _open(url: str, start: int = 0, timeout: float = 120):
    req = urllib.request.Request(url, headers={"User-Agent": "euk-qc-build-db/1"})
    if start:
        req.add_header("Range", f"bytes={start}-")
    return urllib.request.urlopen(req, timeout=timeout)


def download(url: str, dest: Path, retries: int = 6, expect_size: int | None = None,
             check_gzip: bool = False, resume: bool = True) -> Path:
    """Fetch url to dest, resuming a partial dest.part. Skips a finished dest.
    resume=False for small files that change daily (taxdump, assembly summary),
    so a resume never splices two versions together."""
    dest = Path(dest)
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    if not resume:
        part.unlink(missing_ok=True)
    err: BaseException | None = None

    def finish() -> Path:
        size = part.stat().st_size
        if expect_size is not None and size != expect_size:
            part.unlink()
            raise OSError(f"{dest.name}: {size} bytes, expected {expect_size}")
        if check_gzip:
            _check_gzip(part)
        os.replace(part, dest)
        return dest

    for attempt in range(retries):
        have = part.stat().st_size if (resume and part.exists()) else 0
        try:
            try:
                resp = _open(url, have)
            except urllib.error.HTTPError as exc:
                if exc.code != 416 or not part.exists():
                    raise
                # nothing left to fetch: the part may already be whole (a crash or a locked
                # rename after the last byte); keep it when the server's size agrees
                cr = exc.headers.get("Content-Range", "") if exc.headers else ""
                total = int(cr.rsplit("/", 1)[1]) if re.fullmatch(r"bytes \*/\d+", cr.strip()) else expect_size
                if total is not None and part.stat().st_size == total:
                    return finish()
                part.unlink()
                raise OSError("server refused the resume range; starting again") from exc
            with resp:
                status = getattr(resp, "status", 200)
                if have and status != 206:
                    have = 0                       # server ignored the range: start again
                total = resp.headers.get("Content-Length")
                total = int(total) + have if total is not None else None
                with open(part, "ab" if have else "wb") as fh:
                    shutil.copyfileobj(resp, fh, 1 << 20)
            size = part.stat().st_size
            if total is not None and size < total:
                raise OSError(f"short read {size} of {total} bytes")
            return finish()
        except urllib.error.HTTPError as exc:
            if exc.code in (403, 404, 410):
                raise
            err = exc
        except (EOFError, gzip.BadGzipFile, zlib.error) as exc:
            err = exc                               # corrupt download: fetch it whole again
            part.unlink(missing_ok=True)
        except (OSError, http.client.HTTPException) as exc:
            err = exc
        if attempt + 1 < retries:
            wait = min(300, 5 * 2 ** attempt)
            log(f"  retry {attempt + 1}/{retries - 1} for {url} in {wait}s ({err})")
            time.sleep(wait)
    raise OSError(f"could not download {url}: {err}")


def _retry(fn, what: str, retries: int = 6):
    for attempt in range(retries):
        try:
            return fn()
        except urllib.error.HTTPError as exc:
            if exc.code in (403, 404, 410) or attempt + 1 == retries:
                raise
            err = exc
        except (OSError, http.client.HTTPException) as exc:
            if attempt + 1 == retries:
                raise
            err = exc
        wait = min(300, 5 * 2 ** attempt)
        log(f"  retry {attempt + 1}/{retries - 1} for {what} in {wait}s ({err})")
        time.sleep(wait)


def _md5(path: Path) -> str:
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def _check_gzip(path: Path) -> None:
    with gzip.open(path, "rb") as fh:
        while fh.read(1 << 22):
            pass


def list_dir(url: str, pattern: str) -> list[str]:
    """File names in an NCBI FTP-over-HTTPS directory listing matching pattern."""
    def get():
        with _open(url.rstrip("/") + "/") as resp:
            return resp.read().decode("utf-8", "replace")
    html = _retry(get, url)
    rx = re.compile(pattern)
    names = {m for m in re.findall(r'href="([^"/?]+)"', html) if rx.fullmatch(m)}
    return sorted(names, key=lambda n: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", n)])


# --------------------------------------------------------------------------- taxonomy

class Taxdump:
    def __init__(self, folder: Path):
        self.folder = Path(folder)
        self.parent: dict[int, int] = {}
        self.rank: dict[int, str] = {}
        ranks: dict[str, str] = {}
        with open(self.folder / "nodes.dmp", encoding="utf-8") as fh:
            for line in fh:
                p = line.split("\t|\t", 3)
                if len(p) < 3:
                    continue
                t = int(p[0])
                self.parent[t] = int(p[1])
                r = p[2].strip()
                self.rank[t] = ranks.setdefault(r, r)
        self.merged: dict[int, int] = {}
        mpath = self.folder / "merged.dmp"
        if mpath.exists():
            with open(mpath, encoding="utf-8") as fh:
                for line in fh:
                    p = line.split("\t|\t")
                    if len(p) >= 2:
                        self.merged[int(p[0])] = int(p[1].split("\t")[0])

    def resolve(self, taxid: int) -> int | None:
        taxid = self.merged.get(taxid, taxid)
        return taxid if taxid in self.parent else None

    def path(self, taxid: int) -> list[int]:
        out, seen = [], set()
        node = taxid
        while node in self.parent and node not in seen:
            seen.add(node)
            out.append(node)
            if self.parent[node] == node:
                break
            node = self.parent[node]
        return out

    def ancestor_at(self, path: list[int], rank: str) -> int | None:
        """The ancestor at `rank`, or when the lineage skips that rank (common in
        bacteria and protists) the nearest ancestor at a higher rank, so taxa
        without a family share one group per order rather than one per species."""
        allowed = set(GROUP_RANKS[GROUP_RANKS.index(rank):]) if rank in GROUP_RANKS else {rank}
        for node in path:
            if self.rank.get(node) in allowed:
                return node
        return None

    def names_to_taxids(self, wanted: set[str]) -> dict[str, list[tuple[int, bool]]]:
        """name -> [(taxid, is_scientific)] for the wanted names (case-insensitive)."""
        want = {w.lower() for w in wanted}
        out: dict[str, list[tuple[int, bool]]] = {}
        with open(self.folder / "names.dmp", encoding="utf-8") as fh:
            for line in fh:
                p = line.split("\t|\t")
                if len(p) < 4:
                    continue
                key = p[1].lower()
                if key in want:
                    cls = p[3].split("\t")[0]
                    if cls in ("scientific name", "synonym", "equivalent name", "genbank synonym"):
                        out.setdefault(key, []).append((int(p[0]), cls == "scientific name"))
        return out

    def pick(self, cands: list[tuple[int, bool]], under: int = EUKARYOTA, avoid=()) -> int | None:
        if avoid:
            cands = [c for c in cands if not set(self.path(c[0])).intersection(avoid)]
        if not cands:
            return None
        cands = sorted(set(cands), key=lambda c: (under not in self.path(c[0]), not c[1], c[0]))
        return cands[0][0]


def fetch_taxdump(base: str, cache: Path, out: Path) -> Path:
    folder = out / "taxdump"
    if all((folder / f).exists() for f in ("nodes.dmp", "names.dmp")):
        log(f"taxdump: using {folder}")
        return folder
    tgz, md5 = cache / "taxdump.tar.gz", cache / "taxdump.tar.gz.md5"
    for attempt in range(3):
        # NCBI rewrites taxdump often: fetch the checksum fresh and the archive whole, as a pair
        md5.unlink(missing_ok=True)
        try:
            download(f"{base}/pub/taxonomy/taxdump.tar.gz.md5", md5, resume=False)
            want = md5.read_text().split()[0].lower()
        except urllib.error.HTTPError:
            want = None
            log("taxdump: no .md5 next to it, skipping the checksum")
        download(f"{base}/pub/taxonomy/taxdump.tar.gz", tgz, resume=False)
        if want is None or _md5(tgz) == want:
            break
        tgz.unlink()
        log("taxdump: MD5 mismatch (NCBI may have replaced it mid-download); fetching again")
    else:
        raise SystemExit("taxdump.tar.gz failed its MD5 check three times")
    tmp = out / "taxdump.tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tgz, "r:gz") as tar:
        for m in tar:
            if m.isfile() and m.name in ("nodes.dmp", "names.dmp", "merged.dmp", "delnodes.dmp"):
                with tar.extractfile(m) as src, open(tmp / m.name, "wb") as dst:
                    shutil.copyfileobj(src, dst, 1 << 20)
    if folder.exists():
        shutil.rmtree(folder)
    os.replace(tmp, folder)
    log(f"taxdump: written to {folder}")
    return folder


# --------------------------------------------------------------------------- RefSeq assemblies

@dataclass
class Assembly:
    accession: str
    taxid: int
    species_taxid: int
    organism: str
    category: str
    level: str
    date: str
    ftp_path: str
    proteins: int | None
    rule: str = ""
    group: int = 0

    def sort_key(self):
        ref = 0 if self.category in ("reference genome", "representative genome") else 1
        noprot = 1 if self.proteins == 0 else 0
        return (noprot, ref, _LEVEL.get(self.level.lower(), 4), _neg_date(self.date), self.accession)

    def protein_url(self, base: str) -> str:
        path = self.ftp_path.rstrip("/")
        for prefix in ("https://ftp.ncbi.nlm.nih.gov", "http://ftp.ncbi.nlm.nih.gov", "ftp://ftp.ncbi.nlm.nih.gov"):
            if path.startswith(prefix):
                path = base + path[len(prefix):]
                break
        return f"{path}/{path.rstrip('/').rsplit('/', 1)[-1]}_protein.faa.gz"

    @property
    def est_bytes(self) -> int:
        # ~ protein-coding genes x 1.3 isoforms x 520 bytes; prokaryotes and viruses have no isoforms
        if not self.proteins:
            return 1_500_000
        iso = 1.0 if self.rule in ("bacteria", "archaea", "cyanobacteria") else 1.3
        return int(self.proteins * iso * 520)


def _neg_date(d: str) -> str:
    # newest first when sorted ascending
    return "".join(chr(ord("9") - ord(c) + ord("0")) if c.isdigit() else c for c in d)


def read_assembly_summary(path: Path) -> list[Assembly]:
    out = []
    header = None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                cols = line.lstrip("#").strip().split("\t")
                if "assembly_accession" in cols:
                    header = cols
                continue
            if header is None:
                raise ValueError(f"{path}: no '#assembly_accession' header line")
            row = dict(zip(header, line.rstrip("\r\n").split("\t")))
            if row.get("version_status", "latest") != "latest":
                continue
            if row.get("ftp_path", "na") in ("na", ""):
                continue
            if row.get("excluded_from_refseq", "") not in ("", "na"):
                continue
            pc = row.get("protein_coding_gene_count", "")
            try:
                taxid = int(row["taxid"])
                species = int(row.get("species_taxid") or taxid)
            except (KeyError, ValueError):
                continue
            out.append(Assembly(row["assembly_accession"], taxid, species, row.get("organism_name", ""),
                                row.get("refseq_category", "na"), row.get("assembly_level", ""),
                                row.get("seq_rel_date", ""), row["ftp_path"],
                                int(pc) if pc.isdigit() else None))
    return out


def select_assemblies(assemblies: list[Assembly], tax: Taxdump, rules: list[dict]) -> dict[tuple, list[Assembly]]:
    """(rule, group) -> candidates, best first."""
    groups: dict[tuple, list[Assembly]] = {}
    for a in assemblies:
        t = tax.resolve(a.taxid) or tax.resolve(a.species_taxid)
        if t is None:
            continue
        a.taxid = t
        path = tax.path(t)
        pset = set(path)
        for rule in rules:
            if not pset.intersection(rule["clades"]) or pset.intersection(rule.get("exclude", ())):
                continue
            if a.proteins == 0 and not pset.intersection((10239,)):
                break                      # a RefSeq assembly with no annotation (viruses report 0 oddly)
            g = tax.ancestor_at(path, rule["per"]) or next(n for n in path if n in rule["clades"])
            a.rule, a.group = rule["name"], g
            groups.setdefault((rule["name"], g), []).append(a)
            break
    for cands in groups.values():
        cands.sort(key=Assembly.sort_key)
    return groups


# --------------------------------------------------------------------------- FASTA writing



def read_faa(fh):
    """Yield (header, sequence) from a protein FASTA text stream."""
    head, seq = None, []
    for line in fh:
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            if head is not None:
                yield head, "".join(seq)
            head, seq = line[1:], []
        elif head is not None:
            seq.append(line.strip())
    if head is not None:
        yield head, "".join(seq)


def organism_of(header: str) -> str | None:
    """The last balanced [...] at the end of a RefSeq header, so names that
    hold brackets themselves ('[[Candida] glabrata]') come out whole."""
    h = header.rstrip()
    if not h.endswith("]"):
        return None
    depth = 0
    for i in range(len(h) - 1, -1, -1):
        if h[i] == "]":
            depth += 1
        elif h[i] == "[":
            depth -= 1
            if depth == 0:
                name = h[i + 1:-1].strip()
                return name or None
    return None


def _clean(seq: str) -> str:
    return seq.rstrip("*").replace(".", "X").upper()


def _accession(seqid: str) -> str:
    return re.sub(r"\.\d+$", "", seqid)


class Writer:
    def __init__(self, faa: Path, taxonmap: Path):
        self.faa = gzip.open(faa, "wt", encoding="ascii", errors="replace", compresslevel=1, newline="\n")
        self.map = gzip.open(taxonmap, "wt", encoding="ascii", errors="replace", compresslevel=1, newline="\n")
        self.map.write("accession\taccession.version\ttaxid\tgi\n")
        self.seen: set[str] = set()
        self.dupes = 0
        self.n = 0
        self.residues = 0

    def add(self, seqid: str, seq: str, taxid: int) -> bool:
        """Keeps the first protein per accession: the same RefSeq protein listed
        as .1 in one file and .2 in another goes in once."""
        seq = _clean(seq)
        key = _accession(seqid)
        if not seq or key in self.seen:
            self.dupes += bool(seq)
            return False
        self.seen.add(key)
        self.faa.write(f">{seqid}\n")
        for i in range(0, len(seq), 120):
            self.faa.write(seq[i:i + 120] + "\n")
        # makedb runs with --no-parse-seqids, so DIAMOND keys on the whole id (it would
        # otherwise cut any '.suffix', making EukProt 'g1.t1' and 'g1.t2' collide)
        self.map.write(f"{seqid}\t{seqid}\t{taxid}\t0\n")
        self.n += 1
        self.residues += len(seq)
        return True

    def close(self):
        self.faa.close()
        self.map.close()


def _safe_id(text: str, maxlen: int = 60) -> str:
    return re.sub(r"[^A-Za-z0-9_.:-]", "_", text)[:maxlen]


# --------------------------------------------------------------------------- EukProt

def read_eukprot_metadata(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = [l.rstrip("\r\n") for l in fh if l.strip()]
    header = [h.strip().lstrip("\ufeff") for h in lines[0].split("\t")] if lines else []
    if "EukProt_ID" not in header:
        path.unlink()
        raise SystemExit(f"EukProt metadata has no EukProt_ID column (got {header[:3]}); deleted it, run again")
    return [dict(zip(header, l.split("\t"))) for l in lines[1:]]


def eukprot_name_candidates(row: dict) -> list[str]:
    """Most specific first: species name, then genus, then UniEuk clades deepest first."""
    out = []
    name = (row.get("Name_to_Use") or "").replace("_", " ").strip()
    words = name.split()
    if len(words) >= 2 and words[1] not in ("sp.", "sp", "cf.", "aff."):
        out.append(" ".join(words[:2]))
    if words:
        out.append(words[0])
    g = (row.get("Genus_UniEuk") or "").strip()
    if g and g != "N/A":
        out.append(g)
    for tok in reversed([t.strip() for t in (row.get("Taxonomy_UniEuk") or "").split(";")]):
        if tok and tok != "N/A":
            out.append(tok)
    seen, uniq = set(), []
    for n in out:
        if n.lower() not in seen:
            seen.add(n.lower())
            uniq.append(n)
    return uniq


def eukprot_skipped(row: dict) -> bool:
    clades = {t.strip() for t in (row.get("Taxonomy_UniEuk") or "").split(";")}
    return any(c in clades for c in EUKPROT_SKIP_CLADES)


# --------------------------------------------------------------------------- the build

@dataclass
class Build:
    out: Path
    cache: Path
    base: str = NCBI
    diamond: str = "diamond"
    threads: int = 8
    jobs: int = 4
    name: str = "algae_ref"
    rules: list = field(default_factory=lambda: [dict(r) for r in DEFAULT_RULES])
    eukprot: bool = True
    eukprot_all: bool = False
    eukprot_proteins: str = EUKPROT_PROTEINS
    eukprot_metadata: str = EUKPROT_METADATA
    eukprot_size: int | None = EUKPROT_PROTEINS_SIZE
    organelles: bool = True
    max_assemblies: int = 0
    plan_only: bool = False
    keep_fasta: bool = False
    clean: bool = False
    allow_missing: bool = False
    viruses: bool = True
    summary_name: str = "assembly_summary_refseq.txt"

    def run(self) -> int:
        self.out.mkdir(parents=True, exist_ok=True)
        self.cache.mkdir(parents=True, exist_ok=True)
        dmnd = self.out / f"{self.name}.dmnd"
        if dmnd.exists() and not self.plan_only:
            log(f"{dmnd} already exists; delete it to rebuild")
            return 0
        taxfolder = fetch_taxdump(self.base, self.cache, self.out)
        log("taxdump: loading nodes")
        tax = Taxdump(taxfolder)

        summary = download(f"{self.base}/genomes/ASSEMBLY_REPORTS/{self.summary_name}",
                           self.cache / self.summary_name, resume=False)
        assemblies = read_assembly_summary(summary)
        groups = select_assemblies(assemblies, tax, self.rules)
        picks = [c[0] for c in groups.values()]
        picks.sort(key=lambda a: ([r["name"] for r in self.rules].index(a.rule), a.accession))
        if self.max_assemblies:
            picks = _spread(picks, self.max_assemblies)
        self._write_plan(picks, groups)
        if self.plan_only:
            return 0

        # downloads ------------------------------------------------------------------
        got, missing = self._download_assemblies(picks, groups)
        if missing:
            log(f"download: retrying the {len(missing)} groups that failed")
            again, missing = self._download_assemblies([a for a in picks if a.accession in set(missing)], groups)
            got = sorted(got + again, key=lambda x: x[0].accession)
        if missing:
            shown = f"{', '.join(missing[:10])}{'...' if len(missing) > 10 else ''}"
            if self.allow_missing or missing_tolerated(len(missing), len(picks)):
                log(f"WARNING: building without {len(missing)} of {len(picks)} RefSeq assemblies that have no "
                    f"downloadable protein file ({shown}); they are listed in {self.name}.build.json")
            else:
                log(f"stopping before the database is built: {len(missing)} of {len(picks)} assemblies could not "
                    f"be downloaded ({shown}), more than 10 or 2%, which looks like a network or NCBI problem. "
                    f"Run the same command again to retry them, or add --allow-missing to build without them.")
                return 3
        organelle_files = self._download_organelles() if self.organelles else {}
        viral_files = self._download_division("viral") if self.viruses else []
        eukprot = self._download_eukprot() if self.eukprot else None

        # combine ------------------------------------------------------------------------
        faa = self.cache / f"{self.name}.faa.gz"
        tmap = self.cache / f"{self.name}.taxonmap.tsv.gz"
        osub = self.out / "organelle_subjects.tsv"
        marker = self.cache / f"{self.name}.combine.json"
        # reuse a finished combine only when it was made from exactly these inputs
        fingerprint = {"combine_format": 3,      # 3: one protein per accession; taxon map keyed on full ids
                       "assemblies": sorted(str(p) for _, p in got),
                       "organelles": sorted(str(p) for fs in organelle_files.values() for p in fs),
                       "eukprot": [str(p) for p in eukprot] if eukprot else None,
                       "eukprot_size": eukprot[1].stat().st_size if eukprot else None,
                       "viral": sorted(str(p) for p in viral_files),
                       "eukprot_all": self.eukprot_all,
                       "eukprot_mislabelled": MISLABELLED_EUKPROT_SETS, "missing": missing}
        stats = None
        if marker.exists() and faa.exists() and tmap.exists() and osub.exists():
            old = json.loads(marker.read_text(encoding="utf-8"))
            if old.get("fingerprint") == fingerprint:
                stats = old["stats"]
                log(f"combine: already done from the same inputs ({stats['proteins']:,} proteins), reusing {faa}")
        if stats is None:
            marker.unlink(missing_ok=True)
            stats = self._combine(tax, got, organelle_files, eukprot, faa, tmap, osub, viral_files)
            stats["missing_assemblies"] = missing
            marker.write_text(json.dumps({"fingerprint": fingerprint, "stats": stats}, indent=2), encoding="utf-8")

        # makedb -------------------------------------------------------------------------
        tmp_db = self.out / f"{self.name}.tmp"
        cmd = [self.diamond, "makedb", "--in", str(faa), "-d", str(tmp_db), "--threads", str(self.threads),
               "--no-parse-seqids",
               "--taxonmap", str(tmap), "--taxonnodes", str(taxfolder / "nodes.dmp"),
               "--taxonnames", str(taxfolder / "names.dmp")]
        log("makedb: " + " ".join(cmd))
        res = subprocess.run(cmd)
        if res.returncode != 0:
            log(f"diamond makedb failed with exit code {res.returncode}")
            return 4
        tmp_dmnd = self.out / f"{self.name}.tmp.dmnd"
        stats["dmnd_gb"] = round(tmp_dmnd.stat().st_size / 1e9, 2)
        stats["self_test"] = self._self_test(tmp_dmnd, faa, stats["proteins"])
        stats["diamond_version"] = _diamond_version(self.diamond)
        stats["built"] = time.strftime("%Y-%m-%d %H:%M:%S")
        (self.out / f"{self.name}.build.json").write_text(json.dumps(stats, indent=2), encoding="utf-8")
        if stats["self_test"] != "ok":
            log(f"self-test {stats['self_test']}: the database was left as {tmp_dmnd} and is NOT ready. "
                f"Check the DIAMOND version and the taxon map, then run again.")
            return 1
        os.replace(tmp_dmnd, dmnd)
        marker.unlink(missing_ok=True)
        log(f"done: {dmnd} ({stats['dmnd_gb']} GB, {stats['proteins']:,} proteins); self-test ok")
        if not self.keep_fasta:
            faa.unlink(missing_ok=True)
        if self.clean:
            shutil.rmtree(self.cache, ignore_errors=True)
        return 0

    # ----------------------------------------------------------------------------------
    def _write_plan(self, picks, groups):
        by_rule: dict[str, list] = {}
        for a in picks:
            by_rule.setdefault(a.rule, []).append(a)
        plan = self.out / f"{self.name}.plan.tsv"
        with open(plan, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("rule\tgroup_taxid\taccession\ttaxid\torganism\trefseq_category\tassembly_level\t"
                     "protein_coding_genes\test_mb\n")
            for a in picks:
                fh.write(f"{a.rule}\t{a.group}\t{a.accession}\t{a.taxid}\t{a.organism}\t{a.category}\t"
                         f"{a.level}\t{a.proteins if a.proteins is not None else ''}\t{a.est_bytes / 1e6:.1f}\n")
        total = 0
        for rule in self.rules:
            sel = by_rule.get(rule["name"], [])
            est = sum(a.est_bytes for a in sel)
            total += est
            log(f"plan: {rule['name']:<20} {len(sel):>5} assemblies  ~{est / 1e9:5.1f} GB of protein FASTA")
        extra = (0.6 if self.organelles else 0) + (7.5 if self.eukprot else 0) + (0.4 if self.viruses else 0)
        log(f"plan: RefSeq total ~{total / 1e9:.1f} GB; with organelles and EukProt (before its "
            f"overlap is dropped) up to ~{total / 1e9 + extra:.0f} GB. The .dmnd is about the same size. "
            f"List: {plan}")

    def _download_assemblies(self, picks, groups) -> tuple[list[tuple[Assembly, Path]], list[str]]:
        folder = self.cache / "refseq"
        got, failed = [], []

        def one(a: Assembly):
            cands = groups[(a.rule, a.group)]
            for c in cands[cands.index(a):]:
                dest = folder / f"{c.accession}.faa.gz"
                try:
                    return c, download(c.protein_url(self.base), dest, check_gzip=True)
                except urllib.error.HTTPError as exc:
                    if exc.code not in (403, 404, 410):
                        raise
                    log(f"  {c.accession}: no protein file ({exc.code}), trying the next in its group")
            return a, None

        log(f"download: {len(picks)} RefSeq protein files with {self.jobs} at a time")
        with cf.ThreadPoolExecutor(self.jobs) as pool:
            futs = {pool.submit(one, a): a for a in picks}
            for i, fut in enumerate(cf.as_completed(futs), 1):
                try:
                    a, path = fut.result()
                except Exception as exc:          # noqa: BLE001 - report and carry on
                    failed.append(futs[fut].accession)
                    log(f"  {futs[fut].accession}: {exc}")
                    continue
                if path is None:
                    failed.append(a.accession)
                else:
                    got.append((a, path))
                if i % 100 == 0 or i == len(picks):
                    log(f"download: {i}/{len(picks)} done")
        got.sort(key=lambda x: x[0].accession)
        return got, sorted(failed)

    def _download_division(self, div: str) -> list[Path]:
        url = f"{self.base}/refseq/release/{div}"
        names = list_dir(url, rf"{div}\.\d+\.protein\.faa\.gz")
        if not names:
            raise SystemExit(f"no protein files listed at {url}/")
        files = [download(f"{url}/{n}", self.cache / "division" / n, check_gzip=True) for n in names]
        log(f"RefSeq release {div}: {len(names)} protein file(s)")
        return files

    def _download_organelles(self) -> dict[str, list[Path]]:
        return {kind: self._download_division(div) for div, kind in ORGANELLE_DIVISIONS.items()}

    def _download_eukprot(self):
        meta = download(self.eukprot_metadata, self.cache / "eukprot" / "EukProt_included_data_sets.txt")
        log("EukProt: downloading the protein archive (5.5 GB, resumable)")
        tgz = download(self.eukprot_proteins, self.cache / "eukprot" / "EukProt_proteins.tgz",
                       expect_size=self.eukprot_size)
        return meta, tgz

    # ----------------------------------------------------------------------------------
    def _combine(self, tax, got, organelle_files, eukprot, faa, tmap, osub, viral_files=()) -> dict:
        stats: dict = {"assemblies": len(got), "proteins": 0, "by_source": {}}
        # names to resolve: organelle organisms and EukProt species
        wanted: set[str] = set()
        org_names: dict[Path, set[str]] = {}
        for files in list(organelle_files.values()) + [list(viral_files)]:
            for f in files:
                with gzip.open(f, "rt", encoding="utf-8", errors="replace") as fh:
                    names = {organism_of(l) for l in fh if l.startswith(">")}
                names.discard(None)
                org_names[f] = names
                wanted |= names
                wanted |= {n.split()[0] for n in names}
        rows = []
        if eukprot:
            rows = read_eukprot_metadata(eukprot[0])
            for r in rows:
                wanted |= set(eukprot_name_candidates(r))
        log(f"combine: resolving {len(wanted):,} organism names against names.dmp")
        cands = tax.names_to_taxids(wanted)

        def name_taxid(names, avoid=(), under=EUKARYOTA) -> int | None:
            for n in names:
                t = tax.pick(cands.get(n.lower(), []), under=under, avoid=avoid)
                if t:
                    return t
            return None

        tmp_faa, tmp_map, tmp_osub = (Path(str(p) + ".tmp") for p in (faa, tmap, osub))
        w = Writer(tmp_faa, tmp_map)
        try:
            self._write_all(w, tax, got, organelle_files, eukprot, rows, name_taxid, tmp_osub, stats, viral_files)
        finally:
            w.close()
        for tmp, final in ((tmp_faa, faa), (tmp_map, tmap), (tmp_osub, osub)):
            os.replace(tmp, final)
        stats["duplicate_accessions_skipped"] = w.dupes
        log(f"combine: {w.n:,} proteins, {w.residues / 1e9:.2f} G residues "
            f"({w.dupes:,} repeats of an accession already written were skipped)")
        return stats

    def _write_all(self, w, tax, got, organelle_files, eukprot, rows, name_taxid, tmp_osub, stats, viral_files=()):
        refseq_species = set()
        for a, path in got:
            n0 = w.n
            with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
                for head, seq in read_faa(fh):
                    w.add(head.split()[0], seq, a.taxid)
            refseq_species.add(next((n for n in tax.path(a.taxid) if tax.rank.get(n) == "species"), a.taxid))
            stats["by_source"][a.rule] = stats["by_source"].get(a.rule, 0) + (w.n - n0)
        log(f"combine: {w.n:,} proteins from {len(got)} RefSeq assemblies")

        unresolved = 0
        with open(tmp_osub, "w", encoding="utf-8", newline="\n") as osfh:
            osfh.write("# subject\tcompartment (RefSeq release plastid / mitochondrion proteins)\n")
            for kind, files in organelle_files.items():
                n0 = w.n
                for f in files:
                    with gzip.open(f, "rt", encoding="utf-8", errors="replace") as fh:
                        for head, seq in read_faa(fh):
                            org = organism_of(head)
                            t = name_taxid([org, org.split()[0]]) if org else None
                            if t is None:
                                unresolved += 1
                                t = EUKARYOTA
                            sid = head.split()[0]
                            w.add(sid, seq, t)
                            osfh.write(f"{sid}\t{kind}\n")
                stats["by_source"][kind] = w.n - n0
        if organelle_files:
            log(f"combine: organelle proteins added; {unresolved:,} had an organism name not in the taxdump "
                f"(kept, as Eukaryota)")
        stats["organelle_unresolved_names"] = unresolved

        if viral_files:
            n0, unresolved = w.n, 0
            for f in viral_files:
                with gzip.open(f, "rt", encoding="utf-8", errors="replace") as fh:
                    for head, seq in read_faa(fh):
                        org = organism_of(head)
                        t = name_taxid([org], under=VIRUSES) if org else None
                        if t is None or VIRUSES not in tax.path(t):
                            unresolved += 1
                            t = VIRUSES
                        w.add(head.split()[0], seq, t)
            stats["by_source"]["viral"] = w.n - n0
            stats["viral_unresolved_names"] = unresolved
            log(f"combine: {w.n - n0:,} viral proteins; {unresolved:,} kept as Viruses (name not in the taxdump)")

        if eukprot:
            stats["eukprot"] = self._add_eukprot(w, tax, rows, eukprot[1], name_taxid, refseq_species)
        stats["proteins"] = w.n
        stats["residues"] = w.residues

    def _add_eukprot(self, w, tax, rows, tgz, name_taxid, refseq_species) -> dict:
        info = {}
        n_mislabelled = 0
        for r in rows:
            eid = (r.get("EukProt_ID") or "").strip()
            if not eid:
                continue
            if eid in MISLABELLED_EUKPROT_SETS:
                info[eid] = None
                n_mislabelled += 1
                continue
            if not self.eukprot_all and eukprot_skipped(r):
                info[eid] = None
                continue
            # a protist named like an animal, fungal or plant genus must not take that taxid
            avoid = () if self.eukprot_all else (METAZOA, FUNGI, EMBRYOPHYTA)
            t = name_taxid(eukprot_name_candidates(r), avoid) or EUKARYOTA
            sp = next((n for n in tax.path(t) if tax.rank.get(n) == "species"), None)
            if not self.eukprot_all and sp is not None and sp in refseq_species:
                info[eid] = None
                continue
            info[eid] = t
        st = {"data_sets_listed": len(info), "data_sets_used": 0, "proteins": 0,
              "skipped_animal_fungus_plant_or_in_refseq": sum(1 for v in info.values() if v is None) - n_mislabelled,
              "skipped_mislabelled": n_mislabelled,
              "taxid_only_eukaryota": sum(1 for v in info.values() if v == EUKARYOTA)}
        n0 = w.n
        with tarfile.open(tgz, "r|gz") as tar:
            for m in tar:
                if not m.isfile():
                    continue
                base = m.name.rsplit("/", 1)[-1]
                mt = re.match(r"(EP\d{5})[_.]", base)
                if not mt or not re.search(r"\.(fa|faa|fasta|fas|pep)(\.gz)?$", base) or info.get(mt.group(1)) is None:
                    continue
                eid, taxid = mt.group(1), info[mt.group(1)]
                raw = tar.extractfile(m)
                if base.endswith(".gz"):
                    raw = gzip.GzipFile(fileobj=raw)
                fh = (line.decode("utf-8", "replace") for line in raw)
                for i, (head, seq) in enumerate(read_faa(fh)):
                    sid = head.split()[0] if head.split() else ""
                    sid = _safe_id(sid, 200) if sid.startswith(eid) else f"{eid}_{_safe_id(sid) or i}"
                    w.add(sid, seq, taxid)
                st["data_sets_used"] += 1
        st["proteins"] = w.n - n0
        if not st["data_sets_used"]:
            raise SystemExit("EukProt: no protein data set was read from the archive; check "
                             f"{tgz} and the metadata file, or use --no-eukprot")
        log(f"combine: EukProt {st['data_sets_used']} data sets, {st['proteins']:,} proteins "
            f"({st['skipped_animal_fungus_plant_or_in_refseq']} sets skipped as animal, fungus, "
            f"land plant or already in RefSeq, {n_mislabelled} as mislabelled)")
        return st

    def _self_test(self, dmnd: Path, faa: Path, total: int) -> str:
        """Search a few database proteins against the database: each must find
        itself and come back with a taxid, or makedb did not take the taxonomy."""
        q = self.cache / "selftest.faa"
        picked = []
        stride = max(1, total // 30)          # spread over RefSeq, organelle and EukProt proteins
        with gzip.open(faa, "rt", encoding="ascii") as fh:
            for i, (head, seq) in enumerate(read_faa(fh)):
                if i % stride == 0 and len(seq) >= 50:
                    picked.append((head, seq))
                if len(picked) >= 30 or i >= 31 * stride:
                    break
        q.write_text("".join(f">{h}\n{s}\n" for h, s in picked), encoding="ascii")
        o = self.cache / "selftest.tsv"
        res = subprocess.run([self.diamond, "blastp", "-q", str(q), "-d", str(dmnd), "-o", str(o),
                              "--threads", str(self.threads), "--max-target-seqs", "1", "--quiet",
                              "--outfmt", "6", "qseqid", "sseqid", "staxids"])
        if res.returncode != 0:
            return f"failed (diamond exit {res.returncode})"
        rows = [l.rstrip("\n").split("\t") for l in open(o, encoding="utf-8") if l.strip()]
        found = {r[0] for r in rows if len(r) >= 3 and r[2] not in ("", "0")}
        return "ok" if len(found) >= max(1, len(picked) * 3 // 4) else \
            f"failed ({len(found)} of {len(picked)} queries came back with a taxid)"


def _spread(picks: list[Assembly], n: int) -> list[Assembly]:
    """Up to n picks, round-robin over rules so a test build touches every rule."""
    by_rule: dict[str, list] = {}
    for a in picks:
        by_rule.setdefault(a.rule, []).append(a)
    out = []
    while len(out) < n and any(by_rule.values()):
        for lst in by_rule.values():
            if lst and len(out) < n:
                out.append(lst.pop(0))
    return out


def _diamond_version(diamond: str) -> str:
    try:
        return subprocess.run([diamond, "version"], capture_output=True, text=True).stdout.strip()
    except OSError:
        return ""


# --------------------------------------------------------------------------- CLI

def add_parser(sub) -> None:
    b = sub.add_parser("build-db", help="download and build the reference protein database for DIAMOND",
                       description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    b.add_argument("--out", required=True, help=r"database folder, e.g. D:\Algae_Data\db")
    b.add_argument("--diamond", default="diamond", help="diamond executable (default: on PATH)")
    b.add_argument("--threads", type=int, default=os.cpu_count() or 8)
    b.add_argument("--jobs", type=int, default=4, help="parallel downloads (default 4)")
    b.add_argument("--cache", help="download folder (default <out>/_cache); can be deleted after the build")
    b.add_argument("--name", default="algae_ref", help="database name (default algae_ref -> algae_ref.dmnd)")
    b.add_argument("--plan-only", action="store_true",
                   help="choose the assemblies, print the size estimate and write <name>.plan.tsv, then stop")
    b.add_argument("--rules", help="JSON file replacing the assembly selection rules")
    b.add_argument("--no-eukprot", action="store_true", help="leave EukProt out (saves a 5.5 GB download)")
    b.add_argument("--eukprot-all", action="store_true",
                   help="keep EukProt animal, fungal, land-plant and RefSeq-duplicate sets too")
    b.add_argument("--no-viruses", action="store_true", help="leave out RefSeq viral proteins")
    b.add_argument("--no-organelles", action="store_true", help="leave out RefSeq plastid and mitochondrion proteins")
    b.add_argument("--max-assemblies", type=int, default=0, help="cap the RefSeq assemblies (for a quick test build)")
    b.add_argument("--keep-fasta", action="store_true", help="keep the combined FASTA in the cache after the build")
    b.add_argument("--allow-missing", action="store_true",
                   help="build even if more than 10 (or 2%%) of the RefSeq protein files could not be downloaded "
                        "(fewer are always tolerated; all are listed in build.json)")
    b.add_argument("--clean", action="store_true", help="delete the download cache after a successful build")
    b.add_argument("--ncbi-base", default=NCBI, help=argparse.SUPPRESS)
    b.add_argument("--eukprot-proteins-url", default=EUKPROT_PROTEINS, help=argparse.SUPPRESS)
    b.add_argument("--eukprot-metadata-url", default=EUKPROT_METADATA, help=argparse.SUPPRESS)
    b.add_argument("--eukprot-size", type=int, default=EUKPROT_PROTEINS_SIZE, help=argparse.SUPPRESS)


def cmd_build_db(args) -> int:
    out = Path(args.out)
    rules = [dict(r) for r in DEFAULT_RULES]
    if args.rules:
        rules = json.loads(Path(args.rules).read_text(encoding="utf-8"))
    if not args.plan_only and shutil.which(args.diamond) is None and not Path(args.diamond).is_file():
        print(f"diamond not found: {args.diamond} (give --diamond C:\\path\\to\\diamond.exe)", file=sys.stderr)
        return 2
    b = Build(out=out, cache=Path(args.cache) if args.cache else out / "_cache",
              base=args.ncbi_base.rstrip("/"), diamond=args.diamond, threads=args.threads, jobs=args.jobs,
              name=args.name, rules=rules, eukprot=not args.no_eukprot, eukprot_all=args.eukprot_all,
              eukprot_proteins=args.eukprot_proteins_url, eukprot_metadata=args.eukprot_metadata_url,
              eukprot_size=args.eukprot_size if args.eukprot_size > 0 else None,
              organelles=not args.no_organelles, max_assemblies=args.max_assemblies,
              plan_only=args.plan_only, keep_fasta=args.keep_fasta, clean=args.clean,
              allow_missing=args.allow_missing, viruses=not args.no_viruses)
    return b.run()
