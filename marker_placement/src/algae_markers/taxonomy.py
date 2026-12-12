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

# Per-lineage overrides of DEFAULT_THRESHOLDS: marker -> algal group -> thresholds.
DEFAULT_GROUP_THRESHOLDS: dict[str, dict[str, Thresholds]] = {}

DEFAULT_THRESHOLD_STATUS: dict[str, str] = {
    "18S": "provisional, not yet calibrated",
    "16S_plastid": "provisional, not yet calibrated",
    "rbcL": "provisional, not yet calibrated",
}


def thresholds_to_dict(pooled: Thresholds, by_group: dict[str, Thresholds] | None = None) -> dict:
    """The --thresholds JSON form of one marker: rank -> identity, plus an
    optional 'by_group' of the same for single algal lineages."""
    d: dict = pooled.as_dict()
    if by_group:
        d["by_group"] = {g: th.as_dict() for g, th in sorted(by_group.items())}
    return d


def thresholds_from_dict(d: dict) -> tuple[Thresholds, dict[str, Thresholds]]:
    by_group = {g: Thresholds.from_dict(v) for g, v in (d.get("by_group") or {}).items()}
    return Thresholds.from_dict(d), by_group


# Algal lineages, each matched against any rank name of a lineage (PR2 v5
# names). The first rule that matches wins. Used to pick lineage-specific
# thresholds and to spread the calibration across lineages.
ALGAL_GROUPS: tuple[tuple[str, frozenset[str]], ...] = (
    ("diatoms", frozenset({"Bacillariophyceae", "Coscinodiscophyceae", "Mediophyceae", "Diatomeae_X",
                           "Bacillariophyta"})),
    ("other_ochrophytes", frozenset({
        "Bolidophyceae", "Chrysophyceae", "Chrysomerophyceae", "Dictyochophyceae", "Eustigmatophyceae",
        "Pelagophyceae", "Phaeophyceae", "Phaeothamniophyceae", "Pinguiophyceae", "Raphidophyceae",
        "Synchromophyceae", "Xanthophyceae", "Synurophyceae", "Schizocladiophyceae", "Aurearenophyceae",
        "Ochrophyta"})),
    ("green_algae", frozenset({"Chlorophyta", "Prasinodermophyta"})),
    ("charophytes", frozenset({"Charophyceae", "Coleochaetophyceae", "Klebsormidiophyceae",
                               "Mesostigmatophyceae", "Zygnemophyceae", "Chlorokybophyceae"})),
    ("red_algae", frozenset({"Rhodophyta"})),
    ("glaucophytes", frozenset({"Glaucophyta"})),
    ("haptophytes", frozenset({"Haptophyta"})),
    ("cryptophytes", frozenset({"Cryptophyta"})),
    ("dinoflagellates", frozenset({"Dinophyceae"})),
    ("euglenids", frozenset({"Euglenophyceae"})),
    ("chlorarachniophytes", frozenset({"Chlorarachniophyceae"})),
)


def algal_group(lineage: Sequence[str]) -> str | None:
    """The algal lineage of a lineage, or None (land plants and non-algae)."""
    names = set(lineage)
    if "Embryophyceae" in names:
        return None
    for group, taxa in ALGAL_GROUPS:
        if names & taxa:
            return group
    return None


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
