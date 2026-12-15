"""Lineages, from NCBI taxdump or from a lineage TSV, and their LCA.

A Lineage holds one name per canonical rank (None where the source has no
such rank) plus the set of every clade name on the path. Rank names drive the
chimera check; clade names drive the host and organelle rules, because several
of the clades that matter (Embryophyta, for one) carry no rank in NCBI.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from .readers import open_text

RANKS = ("domain", "kingdom", "phylum", "class", "order", "family", "genus", "species")
_RANK_ALIASES = {"superkingdom": "domain", "domain": "domain", "realm": "domain"}
_PREFIX = {"d": "domain", "k": "kingdom", "p": "phylum", "c": "class", "o": "order",
           "f": "family", "g": "genus", "s": "species"}


@dataclass(frozen=True)
class Lineage:
    ranks: tuple                 # len(RANKS), str or None
    clades: frozenset

    def at(self, rank: str) -> str | None:
        return self.ranks[RANKS.index(rank)]

    def has_clade(self, names: Iterable[str]) -> str | None:
        for n in names:
            if n in self.clades:
                return n
        return None

    def deepest(self) -> str | None:
        for name in reversed(self.ranks):
            if name:
                return name
        return None

    def as_string(self) -> str:
        return ";".join(f"{r[0]}__{n}" for r, n in zip(RANKS, self.ranks) if n)


EMPTY = Lineage(tuple([None] * len(RANKS)), frozenset())


def lca(lineages: Iterable[Lineage]) -> Lineage:
    """Rank-wise LCA. A rank missing from some members does not break
    agreement; two different names at a rank end the lineage there."""
    lineages = [lin for lin in lineages if lin is not None]
    if not lineages:
        return EMPTY
    if len(lineages) == 1:
        return lineages[0]
    ranks: list = []
    stopped = False
    for i in range(len(RANKS)):
        if stopped:
            ranks.append(None)
            continue
        names = {lin.ranks[i] for lin in lineages if lin.ranks[i]}
        # A member with no name here but a name deeper sits in a lineage that has no such
        # rank (NCBI gives Chrysophyceae no phylum). It cannot share a name that another
        # member has here, so the LCA ends: an Evosea protein and a Chrysophyceae protein
        # must not give p__Evosea;c__Chrysophyceae.
        if names and any(not lin.ranks[i] and any(lin.ranks[i + 1:]) for lin in lineages):
            stopped = True
            ranks.append(None)
        elif len(names) > 1:
            stopped = True
            ranks.append(None)
        else:
            ranks.append(next(iter(names)) if names else None)
    clades = frozenset.intersection(*(lin.clades for lin in lineages))
    # a clade name below the stopping rank cannot be shared by all, so the
    # intersection is already consistent with the truncated ranks
    return Lineage(tuple(ranks), clades)


class Taxonomy:
    """Maps a key (an NCBI taxid or a subject id) to a Lineage."""

    def __init__(self) -> None:
        self._lineages: dict[str, Lineage] = {}
        self._parent: dict[str, str] = {}
        self._rank: dict[str, str] = {}
        self._names_path: Path | None = None
        self._names: dict[str, str] = {}

    # ---- lineage TSV -----------------------------------------------------------
    @classmethod
    def from_lineage_tsv(cls, path: str | Path) -> "Taxonomy":
        """key <tab> lineage, lineage as 'd__Eukaryota;k__Viridiplantae;p__Chlorophyta;...'.
        Tokens without a recognised prefix (for example 'Embryophyta') are
        clades without a rank."""
        tax = cls()
        with open_text(path) as fh:
            for line in fh:
                line = line.rstrip("\r\n")
                if not line or line.startswith("#"):
                    continue
                key, _, lin = line.partition("\t")
                tax._lineages[key.strip()] = apply_rank_overrides(parse_lineage_string(lin))
        return tax

    # ---- NCBI taxdump ------------------------------------------------------------
    @classmethod
    def from_ncbi_taxdump(cls, nodes: str | Path, names: str | Path) -> "Taxonomy":
        """Loads nodes.dmp now and names.dmp lazily, for the taxids that are
        actually looked up (call prepare() first with all of them). Peak memory
        for the full NCBI taxonomy is about 1 GB."""
        tax = cls()
        with open_text(nodes) as fh:
            for line in fh:
                parts = line.split("\t|\t", 3)
                if len(parts) < 3:
                    continue
                taxid, parent, rank = parts[0].strip(), parts[1].strip(), parts[2].strip()
                tax._parent[taxid] = parent
                tax._rank[taxid] = rank
        tax._names_path = Path(names)
        return tax

    def prepare(self, keys: Iterable[str]) -> None:
        if not self._parent:
            return
        needed: set[str] = set()
        for key in keys:
            if key in self._lineages:
                continue
            for node in self._path(key):
                needed.add(node)
        missing = needed - set(self._names)
        if missing and self._names_path is not None:
            with open_text(self._names_path) as fh:
                for line in fh:
                    parts = line.split("\t|\t")
                    if len(parts) >= 4 and parts[0] in missing and parts[3].startswith("scientific name"):
                        self._names[parts[0]] = parts[1]

    def _path(self, taxid: str) -> list[str]:
        path = []
        node = taxid
        seen = set()
        while node in self._parent and node not in seen:
            seen.add(node)
            path.append(node)
            parent = self._parent[node]
            if parent == node:
                break
            node = parent
        return path

    def lineage(self, key: str | None) -> Lineage | None:
        if not key:
            return None
        if key in self._lineages:
            return self._lineages[key]
        if not self._parent or key not in self._parent:
            return None
        self.prepare([key])
        ranks: list = [None] * len(RANKS)
        clades = set()
        for node in self._path(key):
            name = self._names.get(node)
            if not name or name in ("root", "cellular organisms"):
                continue
            clades.add(name)
            rank = _RANK_ALIASES.get(self._rank.get(node, ""), self._rank.get(node, ""))
            if rank in RANKS:
                ranks[RANKS.index(rank)] = name
        lin = apply_rank_overrides(Lineage(tuple(ranks), frozenset(clades)))
        self._lineages[key] = lin
        return lin

    def __contains__(self, key: str) -> bool:
        return key in self._lineages or key in self._parent


def parse_lineage_string(text: str) -> Lineage:
    ranks: list = [None] * len(RANKS)
    clades = set()
    for token in text.replace("|", ";").split(";"):
        token = token.strip()
        if not token:
            continue
        if len(token) > 3 and token[1:3] == "__":
            name = token[3:].strip()
            rank = _PREFIX.get(token[0].lower())
            if rank and name:
                ranks[RANKS.index(rank)] = name
        else:
            name = token
        if name:
            clades.add(name)
    return Lineage(tuple(ranks), frozenset(clades))


# Where NCBI's ranks disagree with the current classification of an algal group, and the
# disagreement would put a wrong class on a bin. Keyed by a clade name on the lineage (any
# rank, or none); the value names the rank to set and the name to give it, and the names it
# may replace (None: the rank was empty). NCBI files the Cyanidiales and the Galdieriales
# (taxonomy checked 2026-12-14: Cyanidioschyzon merolae and Galdieria sulphuraria both read
# Rhodophyta; Bangiophyceae) under Bangiophyceae, the class of Porphyra and Bangia. Red algal
# systematics has treated them as a class of their own, Cyanidiophyceae, the earliest-diverging
# red algae, since Yoon et al. 2006 (J. Phycol. 42:482). Without the override a Galdieria or
# Cyanidioschyzon bin is labelled c__Bangiophyceae.
RANK_OVERRIDES = {
    "Cyanidiales": ("class", "Cyanidiophyceae", (None, "Bangiophyceae")),
    "Galdieriales": ("class", "Cyanidiophyceae", (None, "Bangiophyceae")),
    "Cavernulicolales": ("class", "Cyanidiophyceae", (None, "Bangiophyceae")),
    "Cyanidiophyceae": ("class", "Cyanidiophyceae", (None, "Bangiophyceae")),
}


def apply_rank_overrides(lin: Lineage) -> Lineage:
    """The lineage with RANK_OVERRIDES applied (unchanged when none applies)."""
    ranks = list(lin.ranks)
    clades = set(lin.clades)
    changed = False
    for clade, (rank, name, replaces) in RANK_OVERRIDES.items():
        if clade not in lin.clades:
            continue
        i = RANKS.index(rank)
        if ranks[i] != name and ranks[i] in replaces:
            if ranks[i]:
                clades.discard(ranks[i])
            ranks[i] = name
            clades.add(name)
            changed = True
    return Lineage(tuple(ranks), frozenset(clades)) if changed else lin
