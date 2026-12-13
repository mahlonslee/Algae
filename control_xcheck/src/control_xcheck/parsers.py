"""Readers for FASTA files and the outputs of compleasm, EukCC 2, Tiara and skani. Standard library only."""

from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path

FASTA_SUFFIXES = (".fa", ".fna", ".fasta", ".fas", ".fsa")


def is_fasta(path: Path) -> bool:
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    return name.endswith(FASTA_SUFFIXES)


def stem(path: Path) -> str:
    name = path.name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    for suf in FASTA_SUFFIXES:
        if name.lower().endswith(suf):
            return name[: -len(suf)]
    return name


def _open(path: Path):
    return gzip.open(path, "rt") if str(path).lower().endswith(".gz") else open(path)


def contig_lengths(path: Path) -> dict[str, int]:
    """First word of each header -> sequence length."""
    out: dict[str, int] = {}
    name = None
    n = 0
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out[name] = n
                name = line[1:].split(None, 1)[0] if line[1:].strip() else f"unnamed_{len(out)}"
                n = 0
            else:
                n += len(line.strip())
    if name is not None:
        out[name] = n
    return out


def gc_and_n50(path: Path) -> tuple[float | None, int]:
    gc = at = 0
    lengths = []
    cur = 0
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    lengths.append(cur)
                cur = 0
                continue
            s = line.strip().upper()
            cur += len(s)
            gc += s.count("G") + s.count("C")
            at += s.count("A") + s.count("T")
    if cur:
        lengths.append(cur)
    lengths.sort(reverse=True)
    half, acc, n50 = sum(lengths) / 2, 0, 0
    for L in lengths:
        acc += L
        if acc >= half:
            n50 = L
            break
    return (round(100 * gc / (gc + at), 2) if gc + at else None), n50


# --------------------------------------------------------------------------- compleasm

_LINE = re.compile(r"^([SDRFIM]):\s*([0-9.]+)%\s*,\s*(\d+)")


def read_compleasm_summary(path: Path) -> dict[str, dict]:
    """summary.txt -> {lineage (e.g. stramenopiles_odb12.2): {S, D, F, I, M (percent), N, complete}}.

    compleasm writes one block per lineage, each opened by `## lineage: <name>`. `complete` is S + D
    (+ R when retrocopies are split out), the number BUSCO and euk_qc call completeness."""
    out: dict[str, dict] = {}
    cur = None
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line.startswith("## lineage:"):
            cur = line.split(":", 1)[1].strip()
            out[cur] = {}
            continue
        if cur is None:
            continue
        m = _LINE.match(line)
        if m:
            out[cur][m.group(1)] = float(m.group(2))
        elif line.startswith("N:"):
            out[cur]["N"] = int(line[2:].strip())
    for v in out.values():
        v["complete"] = round(v.get("S", 0.0) + v.get("D", 0.0) + v.get("R", 0.0), 2)
        v["duplicated"] = round(v.get("D", 0.0) + v.get("R", 0.0), 2)
    return out


def lineage_key(summary: dict[str, dict], lineage: str) -> str | None:
    """The summary key for a short lineage name (`stramenopiles` -> `stramenopiles_odb12.2`)."""
    for k in summary:
        if k == lineage or k.split("_odb", 1)[0] == lineage:
            return k
    return None


# --------------------------------------------------------------------------- EukCC 2

def _num(v) -> float | None:
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return None if x != x else x   # NaN


def read_eukcc(path: Path) -> dict:
    """eukcc.tsv of `eukcc single` (fasta, completeness, contamination, ncbi_lng, ncbi_lng_names)."""
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        return {}
    r = rows[0]
    return {"completeness": _num(r.get("completeness")), "contamination": _num(r.get("contamination")),
            "lineage": (r.get("ncbi_lng_names") or "").strip() if r.get("ncbi_lng_names") not in (None, "NA") else ""}


# --------------------------------------------------------------------------- Tiara

TIARA_GROUPS = {
    "eukarya": "eukarya",
    "organelle": "organelle", "mitochondrion": "organelle", "plastid": "organelle",
    "bacteria": "prokarya", "archaea": "prokarya", "prokarya": "prokarya",
    "unknown": "unknown",
}


def read_tiara(path: Path, lengths: dict[str, int]) -> dict:
    """Tiara out.txt -> share of the bin's bp in each class (percent of all bp, short contigs
    Tiara skipped counted as `too_short`), plus organelle bp split by the second stage."""
    total = sum(lengths.values()) or 1
    bp = {"eukarya": 0, "organelle": 0, "prokarya": 0, "unknown": 0}
    second = {"plastid": 0, "mitochondrion": 0}
    seen = set()
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if not parts or parts[0] == "sequence_id" or len(parts) < 2:
                continue
            name = parts[0].split(None, 1)[0]
            L = lengths.get(name)
            if L is None:
                continue
            seen.add(name)
            grp = TIARA_GROUPS.get(parts[1].strip().lower(), "unknown")
            bp[grp] += L
            if grp == "organelle" and len(parts) > 2:
                s = parts[2].strip().lower()
                if s in second:
                    second[s] += L
    short = sum(L for n, L in lengths.items() if n not in seen)
    out = {f"tiara_{k}_pct": round(100 * v / total, 2) for k, v in bp.items()}
    out["tiara_too_short_pct"] = round(100 * short / total, 2)
    out["tiara_plastid_bp"] = second["plastid"]
    out["tiara_mitochondrion_bp"] = second["mitochondrion"]
    return out


# --------------------------------------------------------------------------- skani

def read_skani(path: Path) -> list[dict]:
    """`skani dist` output: Ref_file Query_file ANI Align_fraction_ref Align_fraction_query ..."""
    out = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.append({"ref": r.get("Ref_file", ""), "query": r.get("Query_file", ""),
                        "ani": _num(r.get("ANI")), "af_ref": _num(r.get("Align_fraction_ref")),
                        "af_query": _num(r.get("Align_fraction_query"))})
    return out


# --------------------------------------------------------------------------- euk_qc

def read_euk_qc_summary(path: Path) -> dict[str, dict]:
    """euk_qc run's summary.tsv, keyed by bin name."""
    with open(path, newline="") as fh:
        return {r["bin"]: r for r in csv.DictReader(fh, delimiter="\t")}
