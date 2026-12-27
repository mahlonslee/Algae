"""A reference data set filed under the wrong organism must not decide a bin's lineage.

EukProt's EP00970 "Alexandrium tamarense" (a dinoflagellate) holds Thalassiosira pseudonana
(a diatom) proteins. On the pilot's two T. pseudonana bins (SRR31615982, SRR31615984) and the
mock community's, some loci tied the two (LCA: Eukaryota) and others hit only EP00970
(Dinophyceae), so no algal clade held half of the assigned bp and the bins were not_algal."""

from __future__ import annotations

import json

from conftest import Scenario

MISLABELLED = "EP00970_Alexandrium_tamarense_P000001"
REAL_DINO = "EP00408_Alexandrium_pacificum_P000001"
DIATOM = "d__Eukaryota;p__Bacillariophyta;c__Thalassiosirophyceae"


def bin_like_the_pilots(other: str) -> Scenario:
    """Assigned bp in about the pilot's proportions: 60% tied, 25% only `other`, 15% diatom."""
    s = Scenario()
    for i in range(12):
        s.contig(f"tied_{i}", 50_000, 10.0, taxon="thaps", extra_taxa=[other], markers=4, pident=96.0)
    for i in range(5):
        s.contig(f"other_{i}", 50_000, 10.0, taxon=other, markers=4, pident=96.0)
    for i in range(3):
        s.contig(f"diatom_{i}", 50_000, 10.0, taxon="thaps", markers=4, pident=96.0)
    return s


def test_t_pseudonana_bin_is_algal(tmp_path):
    r = bin_like_the_pilots(MISLABELLED).run(tmp_path)
    assert r["alga_call"] == "algal_lineage_no_plastid"
    assert r["lineage"] == DIATOM
    assert r["chimera"]["status"] == "pass"
    assert r["nuclear_bp"] == 20 * 50_000       # contigs left without a vote stay in the bin


def test_the_old_call_comes_from_that_data_set(tmp_path):
    # with every hit used, the bin reproduces the pilot's wrong call
    cfg = tmp_path / "all_hits.json"
    cfg.write_text(json.dumps({"ignore_eukprot_sets": []}))
    r = bin_like_the_pilots(MISLABELLED).run(tmp_path / "w", "--config", str(cfg))
    assert r["alga_call"] == "not_algal"
    assert r["lineage"] == "d__Eukaryota;c__Dinophyceae"


def test_other_dinoflagellate_sets_still_vote(tmp_path):
    s = Scenario()
    for i in range(10):
        s.contig(f"dino_{i}", 50_000, 10.0, taxon=REAL_DINO, markers=4, pident=96.0)
    r = s.run(tmp_path)
    assert r["alga_call"] == "algal_lineage_no_plastid"
    assert r["lineage"] == "d__Eukaryota;c__Dinophyceae"


def test_micromonas_bin_is_not_chimeric(tmp_path):
    """EP00982 "Pelagococcus subviridis" (a pelagophyte) holds Micromonas pusilla proteins."""
    s = Scenario()
    for i in range(14):
        s.contig(f"green_{i}", 50_000, 10.0, taxon="micromonas", markers=4, pident=99.0)
    for i in range(6):
        s.contig(f"pelago_{i}", 50_000, 10.0, taxon="EP00982_Pelagococcus_subviridis_P000001",
                 markers=4, pident=99.0)
    r = s.run(tmp_path / "now")
    assert r["chimera"]["status"] == "pass"
    assert r["lineage"] == "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Mamiellophyceae"
    cfg = tmp_path / "all_hits.json"
    cfg.write_text(json.dumps({"ignore_eukprot_sets": ["EP00970"]}))
    before = s.run(tmp_path / "before", "--config", str(cfg))
    assert before["chimera"]["status"] != "pass"
