"""Second opinion from skani (pyskani) on bins whose genome_ani call sits near the species line.

genome_ani's k-mer ANI reads 1 to 2 points above skani on real sister species near 95%
(research/tool-trials/2026-12-22, research/holiday-lanes/review/genome_ani.md). This module
re-measures the flagged bins against their closest references with pyskani, an alignment-based
ANI, and writes skani_check.tsv beside ani.tsv. It changes no call in ani.tsv: it adds one
flag per checked bin for a person (or a later rule) to act on.

Reference genomes are needed as sequence, not sketches. NCBI references are downloaded once
into --genomes-dir and kept there (the same Datasets zip `fetch` uses); a genome added with
`add` is looked up there as <id>.fa / .fna / .fasta (optionally .gz) or <id>.zip.

pyskani is optional: genome_ani itself stays pure Python, and only this command imports it.
"""

from __future__ import annotations

import time
from pathlib import Path

from .db import read_tsv, write_tsv
from .kmers import is_fasta_name, read_fasta
from .search import DEFAULT_MIN_AF, DEFAULT_MIN_ANI, bin_name

DEFAULT_FLAGS = ("ani_near_cutoff",)
DEFAULT_MAX_REFS = 3          # references re-measured per bin, closest first
DEFAULT_REF_WINDOW = 3.0      # ... among those within this many ANI points of the species line
DEFAULT_COMPRESSION = 125     # pyskani's default (the tool trial's setting)

COLUMNS = ["bin", "ga_call", "ga_ani", "ga_af_query", "ga_best_ref", "skani_call", "skani_ani",
           "skani_af_query", "skani_af_ref", "skani_ref", "skani_organism", "refs_checked",
           "refs_missing", "flag", "note"]
HIT_COLUMNS = ["bin", "ref", "organism", "ga_ani", "ga_af_query", "skani_ani", "skani_af_query",
               "skani_af_ref", "status"]

# One flag per checked bin. None of them changes a call.
FLAG_AGREES = "skani_agrees"            # skani gives the same known / not-known answer
FLAG_SAYS_NEW = "skani_says_new"        # genome_ani: known_species; skani: under the species line
FLAG_SAYS_KNOWN = "skani_says_known"    # genome_ani: not known; skani: 95% over 25% of the bin
FLAG_UNCHECKED = "skani_unchecked"      # no reference sequence could be had, or pyskani is missing

KNOWN = "known_species"


def _f(x) -> float | None:
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def selected_bins(ani_rows: list[dict], flags=DEFAULT_FLAGS, every: bool = False) -> list[dict]:
    """The ani.tsv rows to re-measure: those carrying any of `flags`, or every bin with a hit."""
    want = set(flags)
    out = []
    for r in ani_rows:
        if every:
            if r.get("best_ref"):
                out.append(r)
            continue
        have = {f.strip() for f in (r.get("flags") or "").split(",") if f.strip()}
        if have & want:
            out.append(r)
    return out


def refs_for(bin_row: dict, hit_rows: list[dict], *, max_refs: int = DEFAULT_MAX_REFS,
             min_ani: float = DEFAULT_MIN_ANI, window: float = DEFAULT_REF_WINDOW) -> list[dict]:
    """The bin's references to re-measure: its best reference, then other hits within `window`
    points under the species line, closest first, one per reference id."""
    b = bin_row.get("bin", "")
    hits = sorted((h for h in hit_rows if h.get("bin") == b),
                  key=lambda h: -(_f(h.get("ani")) or 0.0))
    out, seen = [], set()
    best = bin_row.get("best_ref", "")
    if best:
        h = next((h for h in hits if h.get("ref") == best), None)
        out.append(h or {"bin": b, "ref": best, "organism": bin_row.get("best_organism", ""),
                         "ani": bin_row.get("ani", ""), "af_query": bin_row.get("af_query", "")})
        seen.add(best)
    for h in hits:
        if len(out) >= max_refs:
            break
        ref = h.get("ref", "")
        if not ref or ref in seen:
            continue
        if (_f(h.get("ani")) or 0.0) < min_ani - window:
            continue
        out.append(h)
        seen.add(ref)
    return out[:max_refs]


def looks_like_ncbi(acc: str) -> bool:
    return acc[:4] in ("GCA_", "GCF_")


def local_genome(genomes_dir: Path, ref: str) -> Path | None:
    """A reference genome already in genomes_dir: <ref>.zip, or a FASTA named after it."""
    z = genomes_dir / f"{ref}.zip"
    if z.is_file() and z.stat().st_size > 0:
        return z
    for f in sorted(genomes_dir.glob(f"{ref}.*")):
        if f.is_file() and is_fasta_name(f.name):
            return f
    return None


def get_genome(genomes_dir: Path, ref: str, *, download=None, log=print) -> tuple[Path | None, str]:
    """(path, status). Downloads an NCBI reference once into genomes_dir and keeps it."""
    have = local_genome(genomes_dir, ref)
    if have is not None:
        return have, "cached"
    if download is None or not looks_like_ncbi(ref):
        return None, "missing"
    genomes_dir.mkdir(parents=True, exist_ok=True)
    dest = genomes_dir / f"{ref}.zip"
    try:
        log(f"  downloading {ref}")
        download(ref, dest)
    except Exception as exc:          # a failed download leaves the bin unchecked, never stops the run
        return None, f"download_failed: {exc}"
    return dest, "downloaded"


def _seqs(path: Path) -> list[bytes]:
    return [s for _, s in read_fasta(path) if s]


def judge(ga_call: str, best: dict | None, *, min_ani: float, min_af: float) -> tuple[str, str]:
    """(skani_call, flag) from the best skani hit (ANI and AF in percent)."""
    if best is None:
        sk = "no_hit"
    elif best["ani"] >= min_ani and best["af_query"] >= min_af:
        sk = KNOWN
    else:
        sk = "below_species_line"
    ga_known = ga_call == KNOWN
    sk_known = sk == KNOWN
    if ga_known == sk_known:
        return sk, FLAG_AGREES
    return sk, (FLAG_SAYS_NEW if ga_known else FLAG_SAYS_KNOWN)


def skani_check(ani_dir: Path, bins: list[Path], genomes_dir: Path, *, flags=DEFAULT_FLAGS,
                every: bool = False, max_refs: int = DEFAULT_MAX_REFS, min_ani: float = DEFAULT_MIN_ANI,
                min_af: float = DEFAULT_MIN_AF, compression: int = DEFAULT_COMPRESSION,
                download=None, pyskani_module=None, log=print) -> dict:
    """Re-measure the selected bins of ani_dir/ani.tsv with pyskani; writes skani_check.tsv and
    skani_check_hits.tsv into ani_dir and returns a summary. ani.tsv is not changed."""
    ani_dir, genomes_dir = Path(ani_dir), Path(genomes_dir)
    rows = read_tsv(ani_dir / "ani.tsv")
    hits = read_tsv(ani_dir / "ani_hits.tsv")
    todo = selected_bins(rows, flags, every)
    files = {bin_name(p): p for p in bins}
    out_rows: list[dict] = []
    out_hits: list[dict] = []
    t0 = time.time()
    ps = pyskani_module
    if ps is None and todo:
        try:
            import pyskani as ps  # noqa: F811  (optional dependency)
        except ImportError:
            ps = None
    for r in todo:
        b = r.get("bin", "")
        base = {"bin": b, "ga_call": r.get("call", ""), "ga_ani": r.get("ani", ""),
                "ga_af_query": r.get("af_query", ""), "ga_best_ref": r.get("best_ref", "")}
        if ps is None:
            out_rows.append({**base, "flag": FLAG_UNCHECKED, "note": "pyskani is not installed (pip install pyskani)"})
            continue
        fa = files.get(b)
        if fa is None:
            out_rows.append({**base, "flag": FLAG_UNCHECKED, "note": "bin FASTA not given"})
            continue
        refs = refs_for(r, hits, max_refs=max_refs, min_ani=min_ani)
        db = ps.Database(compression=compression)
        names, missing = {}, []
        for h in refs:
            ref = h.get("ref", "")
            path, status = get_genome(genomes_dir, ref, download=download, log=log)
            if path is None:
                missing.append(ref)
                out_hits.append({"bin": b, "ref": ref, "organism": h.get("organism", ""),
                                 "ga_ani": h.get("ani", ""), "ga_af_query": h.get("af_query", ""),
                                 "status": status})
                continue
            seqs = _seqs(path)
            if not seqs:
                missing.append(ref)
                continue
            db.sketch(ref, *seqs)
            names[ref] = h
        if not names:
            out_rows.append({**base, "refs_missing": ";".join(missing), "flag": FLAG_UNCHECKED,
                             "note": "no reference sequence available"})
            continue
        got = {}
        for hit in db.query(b, *_seqs(fa)):
            got[hit.reference_name] = {"ani": 100 * hit.identity, "af_query": 100 * hit.query_fraction,
                                       "af_ref": 100 * hit.reference_fraction}
        for ref, h in names.items():
            g = got.get(ref)
            out_hits.append({"bin": b, "ref": ref, "organism": h.get("organism", ""),
                             "ga_ani": h.get("ani", ""), "ga_af_query": h.get("af_query", ""),
                             "skani_ani": f"{g['ani']:.2f}" if g else "",
                             "skani_af_query": f"{g['af_query']:.1f}" if g else "",
                             "skani_af_ref": f"{g['af_ref']:.1f}" if g else "",
                             "status": "measured" if g else "no_skani_hit"})
        # the best skani hit among those covering enough of the bin, else the best at all
        cand = [(ref, g) for ref, g in got.items() if ref in names]
        good = [c for c in cand if c[1]["af_query"] >= min_af]
        pick = max(good or cand, key=lambda c: c[1]["ani"], default=None)
        best = pick[1] if pick else None
        sk_call, flag = judge(base["ga_call"], best, min_ani=min_ani, min_af=min_af)
        out_rows.append({**base, "skani_call": sk_call,
                         "skani_ani": f"{best['ani']:.2f}" if best else "",
                         "skani_af_query": f"{best['af_query']:.1f}" if best else "",
                         "skani_af_ref": f"{best['af_ref']:.1f}" if best else "",
                         "skani_ref": pick[0] if pick else "",
                         "skani_organism": names[pick[0]].get("organism", "") if pick else "",
                         "refs_checked": len(names), "refs_missing": ";".join(missing), "flag": flag,
                         "note": ""})
    ani_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(ani_dir / "skani_check.tsv", COLUMNS, out_rows)
    write_tsv(ani_dir / "skani_check_hits.tsv", HIT_COLUMNS, out_hits)
    counts: dict[str, int] = {}
    for r in out_rows:
        counts[r["flag"]] = counts.get(r["flag"], 0) + 1
    return {"checked": len(out_rows), "flags": counts, "seconds": round(time.time() - t0, 1),
            "pyskani": getattr(ps, "__version__", "") if ps else ""}
