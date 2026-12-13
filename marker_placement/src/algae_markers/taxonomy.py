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


# Defaults. 18S and plastid 16S were calibrated against PR2 5.1.0 by
# leave-one-taxon-out tests (calibrate.py; results and method in
# calibration/ and the README). Each cut-off is the identity above which 90%
# of real same-rank pairs fall, so a "new <rank>" call is wrong about 10% of
# the time when a relative at that rank exists. rbcL is still the provisional
# rule of thumb: its reference must be built from NCBI on the PC first, then
# `python -m algae_markers calibrate --marker rbcL` measures it the same way.
DEFAULT_THRESHOLDS: dict[str, Thresholds] = {
    "18S": Thresholds(species=98.6, genus=96.2, family=92.3, order=90.4, klass=86.8),
    "16S_plastid": Thresholds(species=97.4, genus=92.0, family=87.6, order=86.0, klass=84.9),
    "rbcL": Thresholds(species=98.5, genus=95.0, family=90.0, order=87.0, klass=83.0),
}

# The rules of thumb used before calibration, kept as the baseline that
# `calibrate` reports against.
RULE_OF_THUMB_THRESHOLDS: dict[str, Thresholds] = {
    "18S": Thresholds(species=99.0, genus=97.0, family=95.0, order=92.0, klass=88.0),
    "16S_plastid": Thresholds(species=99.5, genus=98.0, family=96.0, order=93.0, klass=90.0),
    "rbcL": Thresholds(species=98.5, genus=95.0, family=90.0, order=87.0, klass=83.0),
}

# Per-lineage values (see ALGAL_GROUPS), used when the best reference hit is
# in that lineage. Lineages with too little reference data for their own
# calibration, and anything that is not an alga, use DEFAULT_THRESHOLDS.
DEFAULT_GROUP_THRESHOLDS: dict[str, dict[str, Thresholds]] = {
    "18S": {
        "charophytes": Thresholds(species=99.6, genus=97.7, family=92.3, order=90.4, klass=90.3),
        "cryptophytes": Thresholds(species=99.3, genus=98.7, family=98.1, order=98.0, klass=93.0),
        "diatoms": Thresholds(species=98.3, genus=96.6, family=94.5, order=94.0, klass=92.5),
        "dinoflagellates": Thresholds(species=99.0, genus=96.8, family=93.4, order=92.6, klass=91.2),
        "euglenids": Thresholds(species=95.5, genus=83.1, family=79.5, order=77.9, klass=70.0),
        "green_algae": Thresholds(species=99.0, genus=98.5, family=96.8, order=96.7, klass=94.8),
        "haptophytes": Thresholds(species=99.5, genus=98.3, family=97.7, order=96.3, klass=95.7),
        "other_ochrophytes": Thresholds(species=98.9, genus=97.4, family=94.1, order=94.0, klass=93.9),
        "red_algae": Thresholds(species=98.6, genus=97.2, family=93.1, order=92.3, klass=89.7),
    },
    "16S_plastid": {
        "diatoms": Thresholds(species=97.4, genus=97.3, family=97.2, order=97.1, klass=97.0),
        "euglenids": Thresholds(species=96.1, genus=89.7, family=85.7, order=84.1, klass=82.6),
        "green_algae": Thresholds(species=94.8, genus=90.9, family=85.9, order=85.8, klass=84.5),
        "red_algae": Thresholds(species=97.4, genus=96.6, family=94.9, order=94.3, klass=93.0),
    },
}

DEFAULT_THRESHOLD_STATUS: dict[str, str] = {
    "18S": "calibrated on PR2 5.1.0, conservative objective (keep 0.9), per lineage",
    "16S_plastid": "calibrated on PR2 5.1.0, conservative objective (keep 0.9), per lineage",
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
