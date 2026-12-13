"""All thresholds in one place, so a run can be reproduced from its params.json."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

DEFAULT_HOST_CLADES = ["Metazoa", "Embryophyta", "Fungi"]

# Lineages in which (nearly) every member carries a plastid of algal origin.
# Matched against every clade name in a lineage, so either NCBI or
# GTDB-style lineage strings work. Groups that mix photosynthetic and
# heterotrophic members (Euglenida, Dinophyceae, Chrysophyceae) count as
# algal lineages; the plastid evidence then decides the call.
DEFAULT_ALGAL_CLADES = [
    "Chlorophyta", "Prasinodermophyta", "Rhodophyta", "Glaucocystophyceae",
    "Glaucophyta", "Cryptophyceae", "Cryptophyta", "Haptophyta",
    "Bacillariophyta", "Phaeophyceae", "Eustigmatophyceae", "Pelagophyceae",
    "Dictyochophyceae", "Raphidophyceae", "Bolidophyceae", "Chrysophyceae",
    "Synurophyceae", "Xanthophyceae", "Pinguiophyceae", "Chlorarachniophyceae",
    "Euglenophyceae", "Dinophyceae", "Zygnematophyceae", "Charophyceae",
    "Klebsormidiophyceae", "Mesostigmatophyceae", "Chlorokybophyceae",
    "Coleochaetophyceae", "Chromerida", "Ochrophyta",
]

PLASTID_PROK_CLADES = ["Cyanobacteriota", "Cyanobacteria", "Cyanophyceae"]
MITO_PROK_CLADES = ["Alphaproteobacteria"]


@dataclass
class Params:
    # --- DIAMOND taxon votes -------------------------------------------------
    top_hit_fraction: float = 0.90      # hits within 10% of a locus's best bitscore vote (LCA)
    contig_majority: float = 0.50       # share of a contig's vote weight a clade needs
    min_loci_for_call: int = 2          # loci a contig needs before votes can remove it
    locus_overlap: float = 0.5          # blastx hits overlapping this much are one locus

    # --- organelles ---------------------------------------------------------
    organelle_vote_fraction: float = 0.5   # share of loci hitting organelle-encoded proteins
    organelle_depth_ratio: float = 3.0     # cyano/alpha-looking contig this deep vs nuclear = organelle
    min_organelle_bp: int = 20_000         # plastid bp needed to count as photosynthesis evidence

    # --- host veto ------------------------------------------------------------
    host_clades: list = field(default_factory=lambda: list(DEFAULT_HOST_CLADES))
    host_min_fraction: float = 0.5      # stage 1: share of a contig's votes inside a host clade
    host_min_pident: float = 70.0       # stage 1: median identity of those host votes
    host_bin_veto_fraction: float = 0.5  # stage 2: host bp share of the input bin that vetoes it
    # stage 1 by nucleotide match (host_filter's k-mer screen against host reference
    # genomes, --host-screen). Catches host repeats and non-coding DNA, which carry no
    # protein votes. Runs before the organelle rules, so the host's own mitochondrion
    # is not mistaken for the alga's.
    host_kmer_min_containment: float = 0.3  # share of the contig's sampled k-mers in one host genome
    host_kmer_min_hits: int = 3              # and at least this many of them
    host_kmer_algal_guard: bool = True       # keep (and flag) a matching contig whose genes vote algal

    # --- marker completeness ----------------------------------------------------
    ploidy_aware: bool = True           # do not count haplotig-like duplicates as contamination
    haplotig_depth_max: float = 0.70    # copies all below this x nuclear depth look like haplotigs

    # --- chimera (GUNC-like) ------------------------------------------------------
    chimera_ranks: list = field(default_factory=lambda: ["domain", "kingdom", "phylum"])
    warn_ranks: list = field(default_factory=lambda: ["class"])
    max_foreign_fraction: float = 0.05  # foreign share of assigned bp at a checked rank
    warn_foreign_fraction: float = 0.10
    min_foreign_bp: int = 50_000        # ignore foreign signal smaller than this
    min_assigned_fraction: float = 0.05  # below this the check is "not assessable"
    purge_foreign_eukaryotes: bool = False

    # --- eukaryote confirmation ---------------------------------------------------
    min_eukaryote_fraction: float = 0.5  # labelled-eukaryote share of labelled nuclear bp

    # --- tiers ------------------------------------------------------------------
    mq_completeness: float = 50.0
    mq_duplication: float = 10.0
    hq_completeness: float = 90.0
    hq_duplication: float = 5.0
    hq_requires_rrna: bool = True       # as in Xu's bm-qc eukaryote HQ tier (18S or 28S)
    two_eukaryote_cross_taxon_dup: float = 2.0  # % duplicated markers on contigs of different taxa

    min_contig_len: int = 1000          # shorter pieces are dropped from outputs (Xu's post-hoc fix)
    algal_clades: list = field(default_factory=lambda: list(DEFAULT_ALGAL_CLADES))

    @classmethod
    def from_json(cls, path: str | Path) -> "Params":
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        known = {f.name for f in fields(cls)}
        unknown = set(data) - known
        if unknown:
            raise ValueError(f"unknown parameter(s) in {path}: {sorted(unknown)}")
        return cls(**data)

    def to_dict(self) -> dict:
        return asdict(self)
