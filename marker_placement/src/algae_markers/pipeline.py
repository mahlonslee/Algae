"""Run extraction and placement over a folder of bins and write the reports.

Outputs in the chosen folder:

    loci.fasta        every marker found, header = locus id and position
    loci.tsv          one row per locus (kind, position, coverage, introns)
    placements.tsv    one row per placed marker (best hit, novelty, tree)
    bins.tsv          one row per bin: nuclear and plastid identity, flags
    report.json       all of the above in one file
    trees/            one Newick tree per placed marker, readable leaf names
"""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass, field
from pathlib import Path

from .extract import ExtractParams, Locus, _bin_name, extract_bin, write_loci
from .place import PlaceParams, Placement, place_markers
from .refdb import RefSet, load_refsets
from .taxonomy import NOVELTY_ORDER, algal_group, host_category, is_placeholder, lineage_from_str
from .tools import Toolbox

BIN_SUFFIXES = (".fa", ".fasta", ".fna", ".fas", ".fa.gz", ".fasta.gz", ".fna.gz", ".fas.gz")


def find_bins(inputs: list[Path]) -> list[Path]:
    out: list[Path] = []
    for p in inputs:
        p = Path(p)
        if p.is_dir():
            out.extend(sorted(f for f in p.iterdir() if f.is_file() and f.name.lower().endswith(BIN_SUFFIXES)))
        else:
            out.append(p)
    return out


@dataclass
class BinSummary:
    bin: str
    n_18S: int = 0
    n_16S_plastid: int = 0
    n_rbcL: int = 0
    n_other: int = 0
    nuclear_lineage: str = ""
    nuclear_novelty: str = ""
    nuclear_best_identity: float | None = None
    plastid_lineage: str = ""
    plastid_novelty: str = ""
    plastid_best_identity: float | None = None
    photosynthetic_evidence: bool = False
    flags: list[str] = field(default_factory=list)


def unique_bin_names(paths: list[Path]) -> dict[Path, str]:
    """Bin name per file. Per-sample binners name every sample's bins
    bin.1.fa, so when stems collide prefix the parent folder; if that still
    collides, stop rather than merge two bins."""
    stems = [_bin_name(p) for p in paths]
    out: dict[Path, str] = {}
    for p, stem in zip(paths, stems):
        out[p] = f"{p.parent.name}_{stem}" if stems.count(stem) > 1 else stem
    seen: dict[str, Path] = {}
    for p, n in out.items():
        if n in seen:
            raise ValueError(f"bins {seen[n]} and {p} would both be named {n!r}; rename one")
        seen[n] = p
    return out


def _primary(placements: list[Placement], loci: dict[str, Locus]) -> Placement | None:
    if not placements:
        return None
    return max(placements, key=lambda pl: (pl.best_identity is not None, not loci[pl.locus_id].partial,
                                           loci[pl.locus_id].chain_bits))


def summarise_bin(bin_name: str, loci: list[Locus], placements: list[Placement]) -> BinSummary:
    by_id = {l.locus_id: l for l in loci}
    s = BinSummary(bin=bin_name)
    s.n_18S = sum(l.marker == "18S" for l in loci)
    s.n_16S_plastid = sum(l.marker == "16S_plastid" for l in loci)
    s.n_rbcL = sum(l.marker == "rbcL" for l in loci)
    s.n_other = sum(l.marker is None for l in loci)
    nuc = [p for p in placements if p.marker == "18S"]
    pla = [p for p in placements if p.marker in ("rbcL", "16S_plastid")]
    # Prefer rbcL for the plastid call: it resolves species better than 16S. But only among
    # placements with a reference hit, so an rbcL with no usable hit does not hide a good 16S.
    pla = [p for p in pla if p.best_identity is not None] or pla
    pla.sort(key=lambda p: p.marker != "rbcL")
    s.photosynthetic_evidence = bool(s.n_rbcL or s.n_16S_plastid)

    pn = _primary(nuc, by_id)
    if pn:
        s.nuclear_lineage = pn.blast_lineage or pn.tree_lineage
        s.nuclear_novelty = pn.novelty
        s.nuclear_best_identity = pn.best_identity
    pp = _primary([p for p in pla if p.marker == pla[0].marker], by_id) if pla else None
    if pp:
        s.plastid_lineage = pp.blast_lineage or pp.tree_lineage
        s.plastid_novelty = pp.novelty
        s.plastid_best_identity = pp.best_identity

    # Two 18S copies that disagree at class level point to a mixed bin.
    nuc_lins = [lineage_from_str(p.blast_lineage)[:5] for p in nuc if p.blast_lineage]
    if len({l for l in nuc_lins if not is_placeholder(l[-1])}) > 1:
        s.flags.append("multiple_18S_lineages")
    if s.nuclear_lineage:
        host = host_category(tuple(s.nuclear_lineage.split(";")))
        if host:
            s.flags.append(f"host_{host}")
    if s.nuclear_lineage and s.plastid_lineage and _classes_disagree(s.nuclear_lineage, s.plastid_lineage):
        s.flags.append("nuclear_plastid_disagree")
    if s.nuclear_novelty and s.plastid_novelty:
        gap = abs(NOVELTY_ORDER.index(s.nuclear_novelty) - NOVELTY_ORDER.index(s.plastid_novelty)) \
            if s.nuclear_novelty in NOVELTY_ORDER and s.plastid_novelty in NOVELTY_ORDER else 0
        if gap >= 2:
            s.flags.append("marker_novelty_disagree")
    if s.n_18S and not s.photosynthetic_evidence:
        s.flags.append("no_plastid_marker")
    if not s.n_18S and not s.photosynthetic_evidence:
        s.flags.append("no_markers_found")
    for p in placements:
        for f in p.flags:
            tag = f"{p.marker}_{f}"
            if tag not in s.flags:
                s.flags.append(tag)
    return s


# NCBI class name -> the PR2 class that holds the same genera.
CLASS_SYNONYMS = {
    "Zygnematophyceae": "Zygnemophyceae",
    "Synurophyceae": "Chrysophyceae",
}


def _classes_disagree(a: str, b: str) -> bool:
    """Compare class names only: PR2 and NCBI name the ranks above class
    differently (PR2 'Gyrista' versus NCBI 'Ochrophyta'), but class names such
    as Mamiellophyceae or Eustigmatophyceae are mostly shared. Where they are
    not (CLASS_SYNONYMS, and the diatoms, which NCBI splits into about ten
    classes and PR2 into three), a different name is not a disagreement."""
    la, lb = a.split(";"), b.split(";")
    if len(la) < 5 or len(lb) < 5:
        return False
    ca, cb = la[4], lb[4]
    if is_placeholder(ca) or is_placeholder(cb):
        return False
    if algal_group(la) == algal_group(lb) == "diatoms":
        return False
    return CLASS_SYNONYMS.get(ca, ca) != CLASS_SYNONYMS.get(cb, cb)


def run_pipeline(
    bins: list[Path],
    refs_dir: Path | None,
    out_dir: Path,
    tools: Toolbox,
    extract_params: ExtractParams | None = None,
    place_params: PlaceParams | None = None,
    refsets: dict[str, RefSet] | None = None,
    log=print,
) -> dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    work = out_dir / "work"
    refsets = refsets if refsets is not None else (load_refsets(refs_dir) if refs_dir else {})
    if not refsets:
        log("warning: no reference sets found; markers will be extracted but not placed")
    all_loci: list[Locus] = []
    bin_files = find_bins(bins)
    names = unique_bin_names(bin_files)
    for b in bin_files:
        name = names[b]
        log(f"extracting markers from {b} as {name}")
        safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in name)
        loci = extract_bin(b, tools, extract_params, work_dir=work / "extract" / safe, bin_name=name)
        all_loci.extend(loci)
    write_loci(all_loci, out_dir / "loci.fasta")

    placements: list[Placement] = []
    for marker, ref in refsets.items():
        queries = {l.locus_id: l.sequence for l in all_loci if l.marker == marker}
        if not queries:
            continue
        log(f"placing {len(queries)} {marker} sequences")
        placements.extend(place_markers(queries, ref, tools, place_params, work_dir=work / "place",
                                        tree_dir=out_dir / "trees"))

    # Partial loci (short of the seed or cut by a contig end) give a local
    # identity that can overstate similarity; say so on the placement.
    by_locus = {l.locus_id: l for l in all_loci}
    for pl in placements:
        loc = by_locus.get(pl.locus_id)
        if loc is not None and loc.partial and "partial_query" not in pl.flags:
            pl.flags.append("partial_query")

    bin_names = list(dict.fromkeys(names[b] for b in bin_files))
    for n in dict.fromkeys(l.bin for l in all_loci):
        if n not in bin_names:
            bin_names.append(n)
    summaries = []
    for name in bin_names:
        loci = [l for l in all_loci if l.bin == name]
        ids = {l.locus_id for l in loci}
        summaries.append(summarise_bin(name, loci, [p for p in placements if p.locus_id in ids]))

    _write_tsv(out_dir / "loci.tsv", [
        {k: v for k, v in l.to_dict().items() if k != "sequence"} for l in all_loci
    ])
    _write_tsv(out_dir / "placements.tsv", [p.to_dict() for p in placements])
    _write_tsv(out_dir / "bins.tsv", [s.__dict__ for s in summaries])
    report = {
        "bins": [s.__dict__ for s in summaries],
        "placements": [p.to_dict() for p in placements],
        "loci": [l.to_dict() for l in all_loci],
        "references": {m: r.meta for m, r in refsets.items()},
    }
    (out_dir / "report.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    return report


def _write_tsv(path: Path, rows: list[dict]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        if not rows:
            fh.write("")
            return
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (",".join(map(str, v)) if isinstance(v, list) else ("" if v is None else v))
                        for k, v in r.items()})
