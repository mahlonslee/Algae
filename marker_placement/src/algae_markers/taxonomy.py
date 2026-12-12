"""Lineages, lowest common ancestors and identity-based novelty calls.

Every reference sequence carries a lineage on the nine PR2 ranks below. Other
sources (NCBI) are mapped onto the same ranks so that one set of thresholds
and one LCA routine serve every marker. A missing rank is filled with the name
of its parent plus "_X", the convention PR2 itself uses.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

RANKS: tuple[str, ...] = (
    "domain",
    "supergroup",
    "division",
    "subdivision",
    "class",
    "order",
    "family",
    "genus",
    "species",
)
RANK_INDEX = {r: i for i, r in enumerate(RANKS)}

# Ranks on which identity thresholds are defined, from finest to coarsest.
SCORED_RANKS: tuple[str, ...] = ("species", "genus", "family", "order", "class")

# What it means when the best reference identity first reaches a rank.
NOVELTY_BY_DEEPEST_RANK = {
    "species": "known_species",
    "genus": "new_species_candidate",
    "family": "new_genus_candidate",
    "order": "new_family_candidate",
    "class": "new_order_candidate",
    None: "new_class_or_deeper",
}
NOVELTY_ORDER = [
    "known_species",
    "new_species_candidate",
    "new_genus_candidate",
    "new_family_candidate",
    "new_order_candidate",
    "new_class_or_deeper",
]

Lineage = tuple[str, ...]


def clean_name(name: str) -> str:
    """Strip PR2 organelle suffixes such as ':plas' or ':mito'."""
    name = name.strip()
    if ":" in name:
        name = name.split(":", 1)[0]
    return name


def normalise_lineage(names: Sequence[str]) -> Lineage:
    """Pad or trim to len(RANKS), filling gaps PR2-style with '<parent>_X'."""
    out: list[str] = []
    for i in range(len(RANKS)):
        name = clean_name(names[i]) if i < len(names) else ""
        if not name:
            parent = out[-1] if out else "Unknown"
            name = parent if parent.endswith("_X") else parent + "_X"
        out.append(name)
    return tuple(out)


def parse_pr2_header(header: str) -> tuple[str, str, str, Lineage]:
    """Parse a PR2 '*_taxo_long' header.

    Format: id|gene|organelle|strain|domain|supergroup|...|species
    Returns (id, gene, organelle, lineage).
    """
    parts = header.split("|")
    if len(parts) < 13:
        raise ValueError(f"not a PR2 taxo_long header: {header[:80]}")
    seq_id, gene, organelle = parts[0].split()[0], parts[1], parts[2]
    lineage = normalise_lineage(parts[4:13])
    return seq_id, gene, organelle, lineage


def lineage_to_str(lineage: Lineage) -> str:
    return ";".join(lineage)


def lineage_from_str(text: str) -> Lineage:
    return normalise_lineage([x for x in text.strip().split(";")])


def lca(lineages: Iterable[Lineage]) -> Lineage:
    """Longest shared prefix of the lineages (empty tuple if none given)."""
    lineages = list(lineages)
    if not lineages:
        return ()
    out: list[str] = []
    for i in range(len(RANKS)):
        names = {lin[i] for lin in lineages}
        if len(names) != 1:
            break
        out.append(names.pop())
    return tuple(out)


def rank_of_depth(depth: int) -> str | None:
    return RANKS[depth - 1] if depth > 0 else None


def same_at(a: Lineage, b: Lineage, rank: str) -> bool:
    i = RANK_INDEX[rank]
    return len(a) > i and len(b) > i and a[: i + 1] == b[: i + 1]


def consistent(a: Lineage, b: Lineage) -> bool:
    """True when one lineage is a prefix of the other (no contradiction)."""
    n = min(len(a), len(b))
    return a[:n] == b[:n]


@dataclass(frozen=True)
class Thresholds:
    """Minimum percent identity to the best reference for each rank."""

    species: float
    genus: float
    family: float
    order: float
    klass: float

    def for_rank(self, rank: str) -> float:
        return self.klass if rank == "class" else getattr(self, rank)

    def deepest_rank(self, identity: float) -> str | None:
        """Finest rank whose threshold the identity reaches."""
        for rank in SCORED_RANKS:
            if identity >= self.for_rank(rank):
                return rank
        return None

    def novelty(self, identity: float) -> str:
        return NOVELTY_BY_DEEPEST_RANK[self.deepest_rank(identity)]

    def as_dict(self) -> dict[str, float]:
        return {r: self.for_rank(r) for r in SCORED_RANKS}

    @classmethod
    def from_dict(cls, d: dict[str, float]) -> "Thresholds":
        return cls(
            species=float(d["species"]),
            genus=float(d["genus"]),
            family=float(d["family"]),
            order=float(d["order"]),
            klass=float(d["class"]),
        )


# Provisional defaults, to be calibrated against the reference sets (see
# README, "Calibrating the thresholds"). They follow the usual rule of thumb
# that near-full-length 18S separates genera but often not species, plastid
# 16S is slower still, and rbcL evolves several times faster than either.
DEFAULT_THRESHOLDS: dict[str, Thresholds] = {
    "18S": Thresholds(species=99.0, genus=97.0, family=95.0, order=92.0, klass=88.0),
    "16S_plastid": Thresholds(species=99.5, genus=98.0, family=96.0, order=93.0, klass=90.0),
    "rbcL": Thresholds(species=98.5, genus=95.0, family=90.0, order=87.0, klass=83.0),
}

# Lineage names that mark a bin as host or contaminant rather than microalga
# (plan section 3.3, host veto). Matched against any rank of the lineage.
HOST_TAXA = {
    "Metazoa": "animal",
    "Embryophyceae": "land_plant",
    "Fungi": "fungus",
}


def host_category(lineage: Lineage) -> str | None:
    for name in lineage:
        if name in HOST_TAXA:
            return HOST_TAXA[name]
    return None
