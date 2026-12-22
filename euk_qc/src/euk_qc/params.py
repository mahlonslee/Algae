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

# Which BUSCO odb12 lineage sets fit a bin of each clade. A bin graded on a set that does not
# fit its lineage reads low (batch 1: a whole Cyanidioschyzon genome read 48.6% on
# stramenopiles_odb12.2 and about 95% on a red algal set), so euk_qc flags it. The first clade
# (in this order) among the bin's dominant clades decides; eukaryota fits every bin. Clades
# with no odb12 set of their own (Haptophyta, Cryptophyta) are not checked.
DEFAULT_CLADE_MARKER_SETS = {
    "Rhodophyta": ["rhodophyta"],
    "Chlorophyceae": ["chlorophyceae", "chlorophyta", "viridiplantae"],
    "Trebouxiophyceae": ["trebouxiophyceae", "chlorophyta", "viridiplantae"],
    "Chlorophyta": ["chlorophyta", "chlorophyceae", "trebouxiophyceae", "viridiplantae"],
    "Viridiplantae": ["viridiplantae", "chlorophyta", "embryophyta"],
    "Bacillariophyta": ["bacillariophyta", "stramenopiles"],
    "Stramenopiles": ["stramenopiles"],
    "Alveolata": ["alveolata"],
    "Euglenozoa": ["euglenozoa"],
    # No BUSCO set of their own (odb12.2 has none for haptophytes or cryptophytes; research/
    # completeness-ceiling/marker-sources.md). Only eukaryota fits: a finished Guillardia genome
    # reads 51% on stramenopiles_odb12.2 and a Diacronema genome 65%, against 94 and 98% on eukaryota.
    "Haptophyta": ["eukaryota"],
    "Cryptophyceae": ["eukaryota"],
    "Cryptophyta": ["eukaryota"],
}
UNIVERSAL_MARKER_SETS = ["eukaryota"]

# EukProt data sets whose proteins are another organism's under the wrong name. Their DIAMOND
# hits are ignored, and build-db leaves them out.
# EP00970, "Alexandrium tamarense" (a dinoflagellate): 81% of its 20,916 proteins hit one
# Thalassiosira pseudonana bin, at the same identity as T. pseudonana's own RefSeq proteins.
# Every T. pseudonana locus then tied a diatom with a dinoflagellate, so the bin's lineage
# stopped at Eukaryota or read Dinophyceae, and a 33 Mb diatom genome was called not_algal.
# EP00982, "Pelagococcus subviridis" (a pelagophyte): 8,449 of its proteins hit one Micromonas
# pusilla (green alga) bin at a median 100% identity, the same as M. pusilla's own RefSeq
# proteins at the loci both hit; at most 376 hit any other calibration bin.
MISLABELLED_EUKPROT_SETS = ["EP00970", "EP00982"]

PLASTID_PROK_CLADES = ["Cyanobacteriota", "Cyanobacteria", "Cyanophyceae"]
MITO_PROK_CLADES = ["Alphaproteobacteria"]


@dataclass
class Params:
    # --- DIAMOND taxon votes -------------------------------------------------
    top_hit_fraction: float = 0.90      # hits within 10% of a locus's best bitscore vote (LCA)
    contig_majority: float = 0.50       # share of a contig's vote weight a clade needs
    min_loci_for_call: int = 2          # loci a contig needs before votes can remove it
    locus_overlap: float = 0.5          # blastx hits overlapping this much are one locus
    # EukProt sets (EPnnnnn) whose hits are ignored; [] uses every hit
    ignore_eukprot_sets: list = field(default_factory=lambda: list(MISLABELLED_EUKPROT_SETS))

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
    # A duplicated marker whose copies are one and the same sequence (the assembler
    # wrote the locus into two contigs) is one gene, not two. Copies are the same
    # locus when the shorter one shares at least this share of its 21-mers with the
    # longer one, on either strand: about 99% identity or more. Paralogs, and a
    # second organism's copy, share almost none.
    collapse_identical_copies: bool = True
    identical_copy_kmer_share: float = 0.80
    # Flag (label only) a bin whose identical copies reach this share of its markers
    # (percent): much of the genome was written twice, so its size and contig count are
    # inflated until the redundant contigs are removed before release. 0 = never.
    redundant_copies_flag: float = 10.0
    # Ploidy check. Diploid, hybrid and haplotype-split genomes carry two copies of
    # most single-copy genes; finished references reach 10 to 65% "duplication"
    # (Fistulifera 65%, Fragilariopsis 45%, Emiliania 27%, Galdieria partita 23%).
    # A bin's remaining duplicated markers are tested as a group: copies alike in
    # sequence, depth, contig GC and Tiara class. When all agree the bin is flagged
    # possible_ploidy for review. LABEL ONLY: duplication and tier are unchanged,
    # because a merge of two close species (Bathycoccus pair at 94% ANI on the mock,
    # median share 0.43) passes as readily as real ploidy. Real genomes: median 21-mer
    # share of copies 0.21 to 1.00; merged congeneric pairs below 90% ANI: 0.00 to
    # 0.12 (research/papers/ceiling/duplication-rule/).
    ploidy_check: bool = True
    ploidy_min_markers: int = 10            # surplus duplicated markers needed to judge
    ploidy_min_median_kmer_share: float = 0.18   # median 21-mer share between copies
    ploidy_max_median_gc_gap: float = 1.5   # median GC gap (points) between copy contigs
    ploidy_max_depth_ratio: float = 1.5     # max/min depth of a marker's copy contigs
    ploidy_min_depth_consistent: float = 0.80    # share of markers within that ratio
    ploidy_requires_depth: bool = True      # no contig depths: no ploidy call
    ploidy_min_tiara_eukarya: float = 0.95  # of copy contigs Tiara labelled; none labelled: not judged
    ploidy_requires_tiara: bool = False     # True: no Tiara calls means no ploidy call
    # flag a bin graded on a BUSCO set that does not fit its lineage (marker_set_mismatch)
    clade_marker_sets: dict = field(default_factory=lambda: {k: list(v) for k, v in DEFAULT_CLADE_MARKER_SETS.items()})
    # a bin whose lineage fits only eukaryota (above) but was graded on another group's set is
    # tiered on the reference (eukaryota) table when one is given (tier_basis "reference")
    tier_on_reference_without_set: bool = True

    # --- chimera (GUNC-like) ------------------------------------------------------
    chimera_ranks: list = field(default_factory=lambda: ["domain", "kingdom", "phylum"])
    warn_ranks: list = field(default_factory=lambda: ["class"])
    max_foreign_fraction: float = 0.05  # foreign share of assigned bp at a checked rank
    warn_foreign_fraction: float = 0.10
    min_foreign_bp: int = 50_000        # ignore foreign signal smaller than this
    min_assigned_fraction: float = 0.05  # below this the check is "not assessable"
    purge_foreign_eukaryotes: bool = False
    # Flags only: these never change the chimera status or the grade (chimera calibration and
    # audit, 2026-12-17, research/chimera-calibration). 55 is a development value, set on the
    # calibration runs, not a validated cutoff.
    reference_gap_pident: float = 55.0  # bp-weighted median best-hit identity under this: flag
    missing_rank_flag: bool = True      # report assigned bp with no name at a checked rank

    # --- eukaryote confirmation ---------------------------------------------------
    min_eukaryote_fraction: float = 0.5  # labelled-eukaryote share of labelled nuclear bp
    # Prokaryote screen (peer review 2026-12-14, M2). Bacterial genes from soil and culture
    # bacteria often have a bacterial contaminant of a eukaryote reference set (EukProt
    # transcriptomes such as Dinobryon) among their top hits, so the locus LCA loses its
    # domain and the contig was kept as "unknown". Loci are counted as eukaryote (all top
    # hits eukaryote), prokaryote (all Bacteria/Archaea) or mixed (both).
    # A contig with this many loci or more whose eukaryote share is below
    # contig_min_eukaryote_share, and whose prokaryote + mixed share is above half, is
    # removed as prokaryote (unless Tiara calls it eukarya).
    contig_min_eukaryote_share: float = 0.5
    # A bin whose eukaryote share of all locus weight (contigs of min_contig_len or more,
    # before cleaning) is below this is rejected as a prokaryote bin. Batch 0/1: every alga
    # 0.98 or more, every bacterial bin 0.64 or less.
    min_eukaryote_locus_share: float = 0.75
    # With --tiara: a bin whose Tiara-classified bp (contigs of min_contig_len or more) is
    # more than this share bacteria/archaea/prokarya is rejected as a prokaryote bin. Tiara
    # calls about 9% of a real Cyanidioschyzon bin bacterial, so the line is at half.
    max_tiara_prokaryote_fraction: float = 0.5

    # --- tiers ------------------------------------------------------------------
    mq_completeness: float = 50.0
    mq_duplication: float = 10.0
    hq_completeness: float = 90.0
    hq_duplication: float = 5.0
    # The completeness and contamination lines are MIMAG's (Bowers et al. 2017), as the
    # MOSAiC catalogue applies them to eukaryotes (Boulton et al. 2025). See
    # research/field-standards/euk-mag-quality-standards.md.
    # Which duplication sets the tier: "raw" (every duplicated marker, the measure EukCC,
    # BUSCO and published eukaryotic MAG studies use) or "effective" (raw minus identical and
    # haplotig-like copies). Both are always reported.
    tier_duplication: str = "raw"
    # HQ also needs nuclear rRNA. hq_rrna_rule "any": a nuclear 18S or 28S (Xu's bm-qc rule;
    # a 5.8S alone is not enough). "all": every one of hq_rrna_types, which with the default
    # types is the GSC MIMAG checklist's eukaryote high-quality draft (MIxS assembly_qual:
    # LSU, SSU and 5.8S rRNA). "any" stays the default until Dan decides (18 Dec 2026).
    hq_requires_rrna: bool = True
    hq_rrna_rule: str = "any"
    hq_rrna_types: list = field(default_factory=lambda: ["18S", "28S", "5.8S"])
    hq_accepts_linked_rrna: bool = True  # an 18S/28S array link-rrna tied to the bin through the graph counts
    two_eukaryote_cross_taxon_dup: float = 2.0  # % duplicated markers on contigs of different taxa

    # --- relative completeness (lineage kept lists, keptlists.py) ---------------------------
    # Finished genomes of some lineages cannot reach 100% on their BUSCO set (Cyanidiophyceae
    # 85 to 95%, Bangiales 66 to 70% on rhodophyta_odb12.2). The relative completeness counts
    # only the genes complete in every reference genome of the bin's clade.
    relative_completeness: bool = True   # compute it when a kept list fits the bin
    relative_tiering: bool = True        # set the tier on it when the list is calibrated
    relative_min_refs: int = 3           # a list from fewer references is reported, never tiers
    relative_min_markers: int = 300      # and a list must leave this many of the table's markers
    kept_lists_dir: str = ""             # "" = the lists packaged in euk_qc/data/kept_lists
    # Clades whose finished genomes are known to score well under 100% on their own set: a bin
    # of one of them with no calibrated kept list is flagged lineage_ceiling_unknown.
    ceiling_watch_clades: list = field(default_factory=lambda: ["Rhodophyta"])

    min_contig_len: int = 1000          # shorter pieces are dropped from outputs (Xu's post-hoc fix)
    algal_clades: list = field(default_factory=lambda: list(DEFAULT_ALGAL_CLADES))

    def __post_init__(self):
        if self.tier_duplication not in ("raw", "effective"):
            raise ValueError(f"tier_duplication must be 'raw' or 'effective', not {self.tier_duplication!r}")
        if self.hq_rrna_rule not in ("any", "all"):
            raise ValueError(f"hq_rrna_rule must be 'any' or 'all', not {self.hq_rrna_rule!r}")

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
