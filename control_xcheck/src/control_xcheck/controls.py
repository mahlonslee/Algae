"""The batch 0 positive controls and the published genomes they are checked against.

Each reference is chosen at run time from NCBI by taxid (`refs.py`), so a renamed or replaced
assembly is still found; `accession` pins one when given. The `lineages` are the BUSCO odb12.2
sets compleasm grades with: `eukaryota` for every control (the solver bins with it, so it is
reported but not the main grade) and the clade set euk_qc grades with on the PC
(`pc_runbook/pilot.pc.toml`, `[commands] markers`).
"""

from __future__ import annotations

ODB = "odb12.2"   # the lineage version on the PC (D:\Algae_Data\busco\x_*\*_odb12.2)

CONTROLS: dict[str, dict] = {
    "SRR37784535": {
        "organism": "Phaeodactylum tricornutum",
        "genus": "Phaeodactylum",
        "refs": [{"label": "Phaeodactylum_tricornutum", "taxon": "2850",
                  "accession": "GCF_000150955.2"}],
        "lineages": ["eukaryota", "stramenopiles"],
        "grade_lineage": "stramenopiles",
    },
    "ERR13834996": {
        "organism": "Nannochloropsis (N. gaditana or N. oceanica)",
        "genus": "Nannochloropsis",
        # The aquaculture tank may hold either species (CONTROLS.md); skani picks the one that fits.
        "refs": [{"label": "Microchloropsis_gaditana", "taxon": "72520"},
                 {"label": "Nannochloropsis_oceanica", "taxon": "145522"}],
        "lineages": ["eukaryota", "stramenopiles"],
        "grade_lineage": "stramenopiles",
    },
    "SRR7526649": {
        "organism": "Chlamydomonas reinhardtii",
        "genus": "Chlamydomonas",
        "refs": [{"label": "Chlamydomonas_reinhardtii", "taxon": "3055",
                  "accession": "GCF_000002595.2"}],
        "lineages": ["eukaryota", "chlorophyta"],
        "grade_lineage": "chlorophyta",
    },
}

# How far an independent tool may sit from euk_qc before the row is flagged. Points, not percent.
TOLERANCE = {
    "completeness": {"agree": 10.0, "warn": 20.0},    # euk_qc vs compleasm, same lineage set
    "duplication": {"agree": 5.0, "warn": 10.0},      # euk_qc raw duplication vs compleasm D
    "contamination": {"agree": 5.0, "warn": 10.0},    # euk_qc effective duplication vs EukCC
    "prokaryote_bp": {"agree": 5.0, "warn": 10.0},    # euk_qc removed prokaryote share vs Tiara
}

SPECIES_ANI = 95.0    # skani ANI at or above this to the reference: same species (Xu's rule)
SPECIES_AF = 25.0     # ... over at least this share of the bin
