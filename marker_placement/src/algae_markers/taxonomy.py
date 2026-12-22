"""Lineages, lowest common ancestors and identity-based novelty calls.

Every reference sequence carries a lineage on the nine PR2 ranks below. Other
sources (NCBI) are mapped onto the same ranks so that one set of thresholds
and one LCA routine serve every marker. A missing rank is filled with the name
of its parent plus "_X", the convention PR2 itself uses.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass, replace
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


_PLACEHOLDER = re.compile(r"_X+$|_X+_sp\.$|_sp\.$")


def is_placeholder(name: str) -> bool:
    """PR2's stand-ins for a missing or unnamed taxon: 'Dinophyceae_XXX',
    'Cryptomonadales_X', 'Dinophyceae_XXX_sp.', 'Chlorella_sp.'."""
    return bool(_PLACEHOLDER.search(name))


def is_unnamed_species(name: str) -> bool:
    """A species name that names no species: PR2's 'Foo_sp.' and 'Foo_XX_sp.',
    and GenBank's 'Oocystis_sp._LXD61' and 'uncultured_Pelagomonas'."""
    return (is_placeholder(name) or "_X" in name or "_sp._" in name
            or name.lower().startswith(("uncultured", "unidentified", "environmental")))


def majority_lineage(lineages: Iterable[Lineage], fraction: float) -> Lineage:
    """Deepest lineage that at least `fraction` of `lineages` share.

    Walks down the ranks keeping the most common name among the lineages
    that still agree with the names chosen above; the walk stops when that
    name's lineages fall below `fraction` of all of them. fraction=1.0 is
    the strict lowest common ancestor (`lca`). A lower fraction lets a few
    mislabelled or synonym references (PR2 still carries Phaeodactylum
    tricornutum's old name, Nitzschia closterium f. minutissima) sit in the
    tie window without hiding a lineage every other tied hit agrees on."""
    lineages = list(lineages)
    if not lineages:
        return ()
    if fraction >= 1.0:
        return lca(lineages)
    need = fraction * len(lineages)
    active = lineages
    out: list[str] = []
    for i in range(len(RANKS)):
        counts: dict[str, int] = {}
        for lin in active:
            if len(lin) > i:
                counts[lin[i]] = counts.get(lin[i], 0) + 1
        if not counts:
            break
        name = max(sorted(counts), key=counts.get)
        if counts[name] < need:
            break
        out.append(name)
        active = [lin for lin in active if len(lin) > i and lin[i] == name]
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


# Defaults. 18S and plastid 16S were calibrated against PR2 5.1.1 by
# leave-one-taxon-out tests (calibrate.py; results and method in
# calibration/ and the README). Each cut-off is the identity above which 90%
# of tests fall whose closest remaining relative shares exactly that rank, so
# a "new <rank>" call is wrong about 10% of the time when the nearest
# relative is at that rank (less often when it is closer). rbcL is still the provisional
# rule of thumb: its reference must be built from NCBI on the PC first, then
# `python -m algae_markers calibrate --marker rbcL` measures it the same way.
# The marker-wide 18S family and class cut-offs (84.8 and 76.0) are low
# because they pool every lineage, euglenids included; most algal lineages
# have their own, much higher values in DEFAULT_GROUP_THRESHOLDS, and the
# marker-wide set mainly applies to non-algal and sparsely sampled lineages.
DEFAULT_THRESHOLDS: dict[str, Thresholds] = {
    "18S": Thresholds(species=98.6, genus=95.2, family=84.8, order=82.8, klass=76.0),
    "16S_plastid": Thresholds(species=97.4, genus=91.5, family=83.3, order=80.6, klass=80.5),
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
        "charophytes": Thresholds(species=99.6, genus=97.6, family=95.2, order=95.1, klass=95.0),
        "cryptophytes": Thresholds(species=99.3, genus=98.6, family=97.8, order=96.8, klass=92.2),
        "diatoms": Thresholds(species=98.3, genus=96.1, family=94.0, order=92.2, klass=90.3),
        "dinoflagellates": Thresholds(species=99.0, genus=95.2, family=92.5, order=89.4, klass=88.7),
        "euglenids": Thresholds(species=95.5, genus=81.2, family=77.7, order=76.7, klass=70.0),
        "green_algae": Thresholds(species=99.0, genus=98.3, family=96.4, order=96.3, klass=87.1),
        "haptophytes": Thresholds(species=99.5, genus=98.2, family=95.7, order=95.6, klass=94.8),
        "other_ochrophytes": Thresholds(species=98.9, genus=97.0, family=93.5, order=93.4, klass=92.6),
        "red_algae": Thresholds(species=98.6, genus=97.0, family=92.3, order=90.4, klass=86.5),
    },
    "16S_plastid": {
        "diatoms": Thresholds(species=98.0, genus=97.9, family=97.8, order=97.7, klass=96.1),
        "euglenids": Thresholds(species=96.1, genus=88.5, family=84.1, order=83.0, klass=81.0),
        "green_algae": Thresholds(species=94.8, genus=90.9, family=85.2, order=85.1, klass=83.1),
        "red_algae": Thresholds(species=97.4, genus=96.6, family=94.7, order=93.7, klass=90.0),
    },
}

DEFAULT_THRESHOLD_STATUS: dict[str, str] = {
    "18S": "calibrated on PR2 5.1.1, conservative objective (keep 0.9), per lineage",
    "16S_plastid": "calibrated on PR2 5.1.1, conservative objective (keep 0.9), per lineage",
    "rbcL": "provisional, not yet calibrated",
}


def follows_package_defaults(meta: dict) -> bool:
    """Whether a reference folder's meta.json means "use the package defaults".

    Folders built since thresholds_source was added say so directly. Older
    folders don't, but they could still have been built with --thresholds, so
    they follow the defaults only if what they stored is the rule of thumb
    that was the default back then; otherwise their stored values stand."""
    if "thresholds_source" in meta:
        return meta["thresholds_source"] == "package_default"
    stored = meta.get("thresholds")
    marker = meta.get("marker")
    if not isinstance(stored, dict) or marker not in RULE_OF_THUMB_THRESHOLDS:
        return True
    try:
        return Thresholds.from_dict(stored) == RULE_OF_THUMB_THRESHOLDS[marker] and not stored.get("by_group")
    except (KeyError, TypeError, ValueError) as exc:
        logging.getLogger(__name__).warning(
            "meta.json for %s has malformed thresholds (%s); using the package defaults", marker, exc)
        return True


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


def floor_marker_wide(pooled: Thresholds, by_group: dict[str, Thresholds]) -> Thresholds:
    """Keep the marker-wide species and genus cut-offs at or above the lowest
    per-lineage ones.

    The marker-wide set serves lineages with too few references for their own
    calibration. Pooling can push it below every lineage it was pooled from:
    the rbcL calibration gave species 87.3 and genus 87.1, while no lineage of
    its own was under 96.2 and 91.1, so a cryptophyte rbcL at 88% was called a
    known species. The shipped 18S and plastid 16S sets are not affected."""
    if not by_group:
        return pooled
    return replace(pooled,
                   species=max(pooled.species, min(t.species for t in by_group.values())),
                   genus=max(pooled.genus, min(t.genus for t in by_group.values())))


# Algal lineages, each matched against any rank name of a lineage (PR2 v5
# names, plus NCBI's where they differ: the rbcL references come from NCBI). The first rule that matches wins. Used to pick lineage-specific
# thresholds and to spread the calibration across lineages.
ALGAL_GROUPS: tuple[tuple[str, frozenset[str]], ...] = (
    ("diatoms", frozenset({"Bacillariophyceae", "Coscinodiscophyceae", "Mediophyceae", "Diatomeae_X",
                           "Bacillariophyta"})),
    ("other_ochrophytes", frozenset({
        "Bolidophyceae", "Chrysophyceae", "Chrysomerophyceae", "Dictyochophyceae", "Eustigmatophyceae",
        "Pelagophyceae", "Phaeophyceae", "Phaeothamniophyceae", "Pinguiophyceae", "Raphidophyceae",
        "Synchromophyceae", "Xanthophyceae", "Synurophyceae", "Schizocladiophyceae", "Aurearenophyceae",
        "Chrysoparadoxophyceae", "Olisthodiscophyceae", "Phaeosacciophyceae", "Ochrophyta"})),
    ("green_algae", frozenset({"Chlorophyta", "Prasinodermophyta"})),
    ("charophytes", frozenset({"Charophyceae", "Coleochaetophyceae", "Klebsormidiophyceae",
                               "Mesostigmatophyceae", "Zygnemophyceae", "Zygnematophyceae",
                               "Chlorokybophyceae"})),
    ("red_algae", frozenset({"Rhodophyta"})),
    ("glaucophytes", frozenset({"Glaucophyta", "Glaucocystophyceae"})),
    ("haptophytes", frozenset({"Haptophyta"})),
    ("cryptophytes", frozenset({"Cryptophyta", "Cryptophyceae"})),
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
