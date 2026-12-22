"""Reference sets: one folder per marker, holding a BLAST database, the
taxonomy of every sequence and a backbone of one sequence per class.

    refs/
      18S/          from PR2, nuclear 18S of all eukaryotes
      16S_plastid/  from PR2, plastid 16S
      rbcL/         from NCBI (build-rbcl-ncbi) or any FASTA with lineages

Each folder contains ref.fasta, the BLAST files ref.n*, taxonomy.tsv
(id <tab> lineage), backbone.txt (ids) and meta.json (source, counts and the
identity thresholds used for novelty calls).
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator

from .fasta import read_fasta, seq_id, write_fasta
from .taxonomy import (
    DEFAULT_GROUP_THRESHOLDS,
    DEFAULT_THRESHOLD_STATUS,
    DEFAULT_THRESHOLDS,
    RANK_INDEX,
    Lineage,
    Thresholds,
    lineage_from_str,
    algal_group,
    floor_marker_wide,
    follows_package_defaults,
    lineage_to_str,
    parse_pr2_header,
    thresholds_from_dict,
    thresholds_to_dict,
)
from .tools import Toolbox, makeblastdb, run

DB_NAME = "ref"
MARKERS = ("18S", "16S_plastid", "rbcL")

# PR2 selections for each marker: (gene, organelle, domain or None).
PR2_SELECT = {
    "18S": ("18S_rRNA", "nucleus", "Eukaryota"),
    "16S_plastid": ("16S_rRNA", "plastid", None),
}


@dataclass
class RefSet:
    marker: str
    folder: Path
    taxonomy: dict[str, Lineage]
    thresholds: Thresholds
    backbone: list[str] = field(default_factory=list)
    meta: dict = field(default_factory=dict)
    group_thresholds: dict[str, Thresholds] = field(default_factory=dict)

    def thresholds_for(self, lineage: Lineage) -> Thresholds:
        """The thresholds for a reference lineage: its algal group's own set
        where calibration gave one, otherwise the marker-wide set."""
        group = algal_group(lineage)
        return self.group_thresholds.get(group, self.thresholds) if group else self.thresholds

    @property
    def db(self) -> Path:
        return self.folder / DB_NAME

    @property
    def fasta(self) -> Path:
        return self.folder / f"{DB_NAME}.fasta"

    @classmethod
    def load(cls, folder: Path) -> "RefSet":
        folder = Path(folder)
        meta = json.loads((folder / "meta.json").read_text(encoding="utf-8"))
        taxonomy: dict[str, Lineage] = {}
        with open(folder / "taxonomy.tsv", encoding="utf-8") as fh:
            for line in fh:
                if not line.strip():
                    continue
                sid, lin = line.rstrip("\r\n").split("\t", 1)
                taxonomy[sid] = lineage_from_str(lin)
        backbone_file = folder / "backbone.txt"
        backbone = backbone_file.read_text(encoding="utf-8").split() if backbone_file.exists() else []
        marker = meta["marker"]
        # Folders built with the package defaults follow the current defaults,
        # so a new calibration applies without rebuilding; see
        # follows_package_defaults for folders built before thresholds_source.
        if follows_package_defaults(meta):
            pooled = DEFAULT_THRESHOLDS[marker]
            by_group = dict(DEFAULT_GROUP_THRESHOLDS.get(marker, {}))
        else:
            pooled, by_group = thresholds_from_dict(meta["thresholds"])
        pooled = floor_marker_wide(pooled, by_group)
        return cls(
            marker=marker,
            folder=folder,
            taxonomy=taxonomy,
            thresholds=pooled,
            backbone=backbone,
            meta=meta,
            group_thresholds=by_group,
        )

    def backbone_alignment(self) -> dict[str, str]:
        """Precomputed backbone alignment (id -> aligned row), or {}."""
        if not hasattr(self, "_bb_aln"):
            f = self.folder / "backbone.aln.fasta"
            self._bb_aln = {seq_id(h): s.upper() for h, s in read_fasta(f)} if f.exists() else {}
        return self._bb_aln

    def sequences(self, ids: Iterable[str]) -> dict[str, str]:
        wanted = set(ids)
        out = {}
        for header, seq in read_fasta(self.fasta):
            sid = seq_id(header)
            if sid in wanted:
                out[sid] = seq
        return out


def load_refsets(refs_dir: Path) -> dict[str, RefSet]:
    out = {}
    for marker in MARKERS:
        folder = Path(refs_dir) / marker
        if (folder / "meta.json").exists():
            out[marker] = RefSet.load(folder)
    return out


def _clean_seq(seq: str) -> str:
    return seq.upper().replace("U", "T").replace("-", "").replace(".", "")


def iter_pr2(path: Path, marker: str, exclude_taxa: Iterable[str] = ()) -> Iterator[tuple[str, str, Lineage]]:
    """Records of one marker from a PR2 *_SSU_taxo_long.fasta(.gz) file."""
    gene, organelle, domain = PR2_SELECT[marker]
    exclude = set(exclude_taxa)
    for header, seq in read_fasta(path):
        sid, g, org, lineage = parse_pr2_header(header)
        if g != gene or org != organelle:
            continue
        if domain and lineage[0] != domain:
            continue
        if exclude and exclude.intersection(lineage):
            continue
        yield sid, _clean_seq(seq), lineage


def iter_lineage_fasta(path: Path, exclude_taxa: Iterable[str] = ()) -> Iterator[tuple[str, str, Lineage]]:
    """Records from FASTA whose header is 'id<whitespace>lineage;separated;by;semicolons'
    on the nine ranks domain..species (missing ranks may be left empty)."""
    exclude = set(exclude_taxa)
    for header, seq in read_fasta(path):
        parts = header.split(None, 1)
        if len(parts) != 2:
            raise ValueError(f"header lacks a lineage: {header[:80]}")
        lineage = lineage_from_str(parts[1])
        if exclude and exclude.intersection(lineage):
            continue
        yield parts[0], _clean_seq(seq), lineage


# Typical full-length gene sizes; backbone sequences must not exceed these.
MAX_BACKBONE_LEN = {"18S": 2300, "16S_plastid": 1700, "rbcL": 1600}


def choose_backbone(
    records: list[tuple[str, str, Lineage]],
    rank: str = "class",
    max_n_frac: float = 0.01,
    max_len: int = 10**9,
) -> list[str]:
    """One sequence per taxon at `rank`: the longest with few ambiguous bases
    and no longer than max_len. Taxa named '*_X' (unplaced) are skipped."""
    i = RANK_INDEX[rank]
    best: dict[str, tuple[int, str]] = {}
    for sid, seq, lineage in records:
        name = lineage[i]
        if name.endswith("_X"):
            continue
        if len(seq) > max_len:
            continue
        n_amb = sum(1 for c in seq if c not in "ACGT")
        if n_amb > max_n_frac * len(seq):
            continue
        if name not in best or len(seq) > best[name][0]:
            best[name] = (len(seq), sid)
    return sorted(sid for _, sid in best.values())


def build_refset(
    out_dir: Path,
    marker: str,
    records: Iterable[tuple[str, str, Lineage]],
    tools: Toolbox,
    source: str,
    thresholds: Thresholds | None = None,
    group_thresholds: dict[str, Thresholds] | None = None,
    min_length: int = 0,
    backbone_rank: str = "class",
    align_backbone: bool = True,
    threads: int = 4,
    log=print,
) -> RefSet:
    """Write a reference folder and its BLAST database."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    kept: list[tuple[str, str, Lineage]] = []
    seen: set[str] = set()
    for sid, seq, lineage in records:
        if len(seq) < min_length or sid in seen:
            continue
        seen.add(sid)
        kept.append((sid, seq, lineage))
    if not kept:
        raise ValueError(f"no reference sequences for {marker}")
    write_fasta(out_dir / f"{DB_NAME}.fasta", ((sid, seq) for sid, seq, _ in kept))
    with open(out_dir / "taxonomy.tsv", "w", encoding="utf-8", newline="\n") as fh:
        for sid, _, lineage in kept:
            fh.write(f"{sid}\t{lineage_to_str(lineage)}\n")
    backbone = choose_backbone(kept, backbone_rank, max_len=MAX_BACKBONE_LEN.get(marker, 10**9))
    (out_dir / "backbone.txt").write_text("\n".join(backbone) + "\n", encoding="utf-8")
    if thresholds is None:
        th_source = "package_default"
        th_dict = thresholds_to_dict(DEFAULT_THRESHOLDS[marker], DEFAULT_GROUP_THRESHOLDS.get(marker))
        status = DEFAULT_THRESHOLD_STATUS[marker]
    else:
        th_source = "file"
        th_dict = thresholds_to_dict(thresholds, group_thresholds)
        status = "given with --thresholds"
    meta = {
        "marker": marker,
        "source": source,
        "n_sequences": len(kept),
        "n_backbone": len(backbone),
        "backbone_rank": backbone_rank,
        "thresholds": th_dict,
        "thresholds_source": th_source,
        "thresholds_status": status,
    }
    (out_dir / "meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    makeblastdb(tools, out_dir / f"{DB_NAME}.fasta", out_dir / DB_NAME, "nucl")
    if align_backbone and len(backbone) >= 3 and tools.find("mafft", required=False):
        log(f"{marker}: aligning {len(backbone)} backbone sequences with MAFFT (one-off, a few minutes)")
        seqs = {sid: seq for sid, seq, _ in kept}
        bb_in = out_dir / "backbone.fasta"
        write_fasta(bb_in, ((sid, seqs[sid]) for sid in backbone))
        run([tools.find("mafft"), "--auto", "--thread", str(threads), "--quiet", str(bb_in.resolve())],
            stdout_path=out_dir / "backbone.aln.fasta")
    return RefSet.load(out_dir)
