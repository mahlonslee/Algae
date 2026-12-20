"""End-to-end scenarios with known truth."""

from conftest import Scenario, clean_alga


def _rrna(root, contig="alg_0", kinds=("18S", "5_8S", "28S")):
    """An rDNA unit on one contig: 18S, 5.8S and 28S by default (the HQ checklist rule)."""
    p = root / "rrna.gff"
    pos = {"18S": (100, 1900), "5_8S": (2200, 2355), "28S": (2600, 6000)}
    lines = ["##gff-version 3"]
    for k in kinds:
        s, e = pos[k]
        prod = k.replace("_", ".") + " ribosomal RNA"
        lines.append(f"{contig}\tbarrnap:0.9\trRNA\t{s}\t{e}\t1e-50\t+\t.\tName={k}_rRNA;product={prod}")
    p.write_text("\n".join(lines) + "\n")
    return p


def test_clean_alga_is_hq_with_plastid_separated(tmp_root):
    s = clean_alga(completeness=95)
    r = s.run(tmp_root, "--rrna", str(_rrna(tmp_root)))
    assert r["tier"] == "HQ", r["reasons"]
    assert r["alga_call"] == "alga"
    assert r["markers"]["completeness"] == 95.0
    assert r["_contigs"]["cp_1"] == "plastid"
    assert r["plastid_circular"] is True
    assert r["lineage"] == "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Chlorophyceae"
    assert (r["_out"] / "bin1.plastid.fa").exists()
    assert (r["_out"] / "bin1.nuclear.fa").exists()


def test_hq_needs_nuclear_rrna(tmp_root):
    r = clean_alga(completeness=95).run(tmp_root)
    assert r["tier"] == "MQ"
    assert r["hq_markers"] is True
    assert r["missing_rrna"] == ["18S", "28S"]
    assert any(x.startswith("HQ markers, but no nuclear 18S/28S found in the bin") for x in r["reasons"])


def test_hq_default_rule_any_nuclear_rrna(tmp_root):
    # default hq_rrna_rule "any": one nuclear 18S or 28S is enough, as in Xu's bm-qc; a 5.8S alone is not
    r = clean_alga(completeness=95).run(tmp_root, "--rrna", str(_rrna(tmp_root, kinds=("18S",))))
    assert r["tier"] == "HQ", r["reasons"]
    assert r["hq_rrna_rule"] == "any" and r["missing_rrna"] == []
    (tmp_root / "b").mkdir()
    r = clean_alga(completeness=95).run(tmp_root / "b", "--rrna", str(_rrna(tmp_root / "b", kinds=("5_8S",))))
    assert r["tier"] == "MQ" and r["missing_rrna"] == ["18S", "28S"]


def _cfg(root, text):
    root.mkdir(parents=True, exist_ok=True)
    p = root / "p.json"
    p.write_text(text)
    return str(p)


def test_hq_rule_all_needs_18s_28s_and_5_8s(tmp_root):
    # hq_rrna_rule "all": the GSC MIMAG checklist's eukaryote HQ (SSU, LSU, 5.8S)
    cfg = _cfg(tmp_root, '{"hq_rrna_rule": "all"}')
    r = clean_alga(completeness=95).run(tmp_root / "a", "--rrna", str(_rrna(tmp_root, kinds=("18S",))),
                                        "--config", cfg)
    assert r["tier"] == "MQ"
    assert r["missing_rrna"] == ["28S", "5.8S"] and r["hq_rrna_rule"] == "all"
    assert r["reasons"] == ["HQ markers, but nuclear rRNA missing: 28S, 5.8S"]
    r = clean_alga(completeness=95).run(tmp_root / "b", "--rrna", str(_rrna(tmp_root)), "--config", cfg)
    assert r["tier"] == "HQ"


def test_rrna_types_can_sit_on_different_contigs_and_files(tmp_root):
    a = _rrna(tmp_root, "alg_0", ("18S", "5_8S"))
    b = a.with_name("rrna2.gff")
    a.rename(b)
    c = _rrna(tmp_root, "alg_3", ("28S",))
    cfg = _cfg(tmp_root, '{"hq_rrna_rule": "all"}')
    r = clean_alga(completeness=95).run(tmp_root, "--rrna", str(b), str(c), "--config", cfg)
    assert r["tier"] == "HQ", r["reasons"]


def test_bad_hq_rrna_rule_rejected():
    import pytest
    from euk_qc.params import Params
    with pytest.raises(ValueError):
        Params(hq_rrna_rule="most")


def test_rrna_on_removed_contig_does_not_count(tmp_root):
    s = clean_alga(completeness=95)
    s.contig("bac_0", 400_000, 12.0, taxon="ecoli", tiara=("bacteria", "n/a"), pident=90.0)
    r = s.run(tmp_root, "--rrna", str(_rrna(tmp_root, "bac_0")))
    assert r["tier"] == "MQ"
    assert r["nuclear_rrna"] == []


def test_rrna_rule_configurable(tmp_root):
    cfg = tmp_root / "p.json"
    cfg.write_text('{"hq_rrna_types": ["18S"]}')
    r = clean_alga(completeness=95).run(tmp_root, "--rrna", str(_rrna(tmp_root, kinds=("18S",))),
                                        "--config", str(cfg))
    assert r["tier"] == "HQ"
    cfg.write_text('{"hq_requires_rrna": false}')
    r = clean_alga(completeness=95).run(tmp_root / "b", "--config", str(cfg))
    assert r["tier"] == "HQ"
    assert r["missing_rrna"] == []


def test_bacterial_contamination_removed_and_completeness_recomputed(tmp_root):
    s = clean_alga(completeness=80)
    # a bacterium carrying 15 of the eukaryote markers (BUSCO sets are not bacteria-free)
    for i in range(6):
        s.contig(f"bac_{i}", 400_000, 12.0, taxon="ecoli", tiara=("bacteria", "n/a"), pident=90.0,
                 marker_ids=[f"m{90 + i:04d}"] + ([f"m{3 + i:04d}"] if i < 3 else []))
    r = s.run(tmp_root)
    cats = r["_contigs"]
    assert all(cats[f"bac_{i}"] == "prokaryote" for i in range(6))
    assert r["removed_prokaryote_bp"] == 2_400_000
    assert r["markers"]["completeness"] == 80.0
    assert r["markers_before_cleaning"]["completeness"] == 86.0
    assert r["markers_before_cleaning"]["duplicated"] == 3
    assert r["markers"]["duplicated"] == 0
    assert r["tier"] == "MQ"


def test_cyanobacteria_like_deep_contig_is_plastid_not_contamination(tmp_root):
    s = clean_alga(completeness=60)
    # no Tiara label, votes say Cyanobacteria, 20x nuclear depth -> plastid
    s.contig("cp_2", 120_000, 640.0, taxon="synecho", pident=70.0)
    # alphaproteobacteria-like and circular -> mitochondrion
    s.contig("mt_1", 45_000, 31.0, taxon="rickettsia", pident=55.0, circular=True)
    # cyanobacterium at nuclear depth and linear -> a real contaminant
    s.contig("cyano_free", 300_000, 28.0, taxon="synecho", pident=95.0)
    r = s.run(tmp_root)
    assert r["_contigs"]["cp_2"] == "plastid"
    assert r["_contigs"]["mt_1"] == "mitochondrion"
    assert r["_contigs"]["cyano_free"] == "prokaryote"
    assert r["mitochondrion_bp"] == 45_000


def test_host_contigs_purged_but_alga_kept(tmp_root):
    s = clean_alga(completeness=70)
    for i in range(4):
        s.contig(f"coral_{i}", 200_000, 8.0, taxon="coral", tiara=("eukarya", "n/a"), pident=92.0)
    r = s.run(tmp_root)
    assert all(r["_contigs"][f"coral_{i}"] == "host" for i in range(4))
    assert r["host_veto"] is None
    assert r["tier"] == "MQ"


def test_host_dominated_bin_is_vetoed(tmp_root):
    s = Scenario()
    for i in range(30):
        s.contig(f"plant_{i}", 500_000, 5.0, taxon="arabidopsis", tiara=("eukarya", "n/a"),
                 pident=96.0, markers=2)
    s.contig("alg_0", 200_000, 5.0, taxon="chlamy", tiara=("eukarya", "n/a"), markers=5)
    r = s.run(tmp_root)
    assert r["tier"] == "rejected"
    assert "host veto" in " ".join(r["reasons"])


def test_green_alga_not_mistaken_for_land_plant(tmp_root):
    s = clean_alga(completeness=70)
    # tied best hits to a land plant and a green alga: the LCA is Viridiplantae, not Embryophyta
    s.contig("shared_1", 200_000, 30.0, taxon="arabidopsis", extra_taxa=["chlamy"],
             tiara=("eukarya", "n/a"), pident=88.0)
    # best hit to a land plant, but at low identity: could be a streptophyte alga
    s.contig("strepto_1", 200_000, 30.0, taxon="arabidopsis", tiara=("eukarya", "n/a"), pident=48.0)
    r = s.run(tmp_root)
    assert r["_contigs"]["shared_1"] == "eukaryote"
    assert r["_contigs"]["strepto_1"] == "eukaryote"
    assert r["host_veto"] is None


def test_divergent_streptophyte_bin_flagged_not_vetoed(tmp_root):
    s = Scenario()
    for i in range(30):
        s.contig(f"s_{i}", 300_000, 25.0, taxon="arabidopsis", tiara=("eukarya", "n/a"),
                 pident=45.0, markers=3)
    r = s.run(tmp_root)
    assert r["host_veto"] is None
    assert any("low identity" in f for f in r["flags"])


def test_two_algae_chimera_fails(tmp_root):
    s = Scenario()
    for i in range(20):
        s.contig(f"g_{i}", 300_000, 30.0, taxon="chlamy", tiara=("eukarya", "n/a"), markers=3)
    for i in range(10):
        s.contig(f"d_{i}", 300_000, 32.0, taxon="diatom", tiara=("eukarya", "n/a"),
                 marker_ids=[f"m{j:04d}" for j in range(i * 3, i * 3 + 3)])
    r = s.run(tmp_root)
    assert r["chimera"]["status"] == "fail"
    assert r["tier"] == "rejected"
    assert r["markers"]["duplication_cross_taxon"] >= 2.0
    assert any("may_hold_two_eukaryotes" in f for f in r["flags"])


def test_purge_foreign_rescues_mostly_clean_bin(tmp_root):
    s = Scenario()
    for i in range(30):
        s.contig(f"g_{i}", 300_000, 30.0, taxon="chlamy", tiara=("eukarya", "n/a"), markers=2)
    for i in range(3):
        s.contig(f"d_{i}", 300_000, 30.0, taxon="diatom", tiara=("eukarya", "n/a"))
    r = s.run(tmp_root, "--purge-foreign")
    assert all(r["_contigs"][f"d_{i}"] == "foreign_eukaryote" for i in range(3))
    assert r["chimera"]["status"] == "pass"
    assert r["tier"] == "MQ"


def test_small_foreign_signal_passes(tmp_root):
    s = Scenario()
    for i in range(40):
        s.contig(f"g_{i}", 300_000, 30.0, taxon="chlamy", tiara=("eukarya", "n/a"), markers=2)
    s.contig("d_0", 40_000, 30.0, taxon="diatom", tiara=("eukarya", "n/a"))
    r = s.run(tmp_root)
    assert r["chimera"]["status"] == "pass"


def test_novel_alga_with_few_assignments_is_not_assessable_not_failed(tmp_root):
    s = Scenario()
    for i in range(40):
        s.contig(f"n_{i}", 300_000, 30.0, taxon="chlamy" if i == 0 else None,
                 tiara=("eukarya", "n/a"), markers=2)
    r = s.run(tmp_root)
    assert r["chimera"]["status"] == "not_assessable"
    assert r["tier"] == "MQ"


def test_haplotig_duplicates_not_counted_when_ploidy_aware(tmp_root):
    s = Scenario()
    for i in range(30):
        s.contig(f"c_{i}", 300_000, 40.0, taxon="diatom", tiara=("eukarya", "n/a"), markers=2)
    # heterozygous regions assembled twice, each copy at about half depth
    for i in range(8):
        ids = [f"m{900 + i:04d}"]
        s.contig(f"hapA_{i}", 50_000, 20.0, taxon="diatom", tiara=("eukarya", "n/a"), marker_ids=ids)
        s.contig(f"hapB_{i}", 50_000, 19.0, taxon="diatom", tiara=("eukarya", "n/a"), marker_ids=ids)
    s.n_markers = 1000
    r = s.run(tmp_root)
    assert r["markers"]["duplicated"] == 8
    assert r["markers"]["duplication_haplotig_like"] == r["markers"]["duplication"]
    assert r["markers"]["duplication_effective"] == 0.0

    r2 = s.run(tmp_root / "strict", "--no-ploidy-aware")
    assert r2["markers"]["duplication_effective"] == r2["markers"]["duplication"]


def _redundant_scenario(divergence):
    """A diatom at full depth whose assembly wrote 8 loci twice: 8 short
    contigs, each the start of a longer one, so each carries the same marker."""
    s = Scenario()
    for i in range(30):
        s.contig(f"c_{i}", 300_000, 40.0, taxon="diatom", tiara=("eukarya", "n/a"), markers=3)
    for i in range(8):
        ids = [f"m{90 + i:04d}"]
        s.contig(f"long_{i}", 60_000, 40.0, taxon="diatom", tiara=("eukarya", "n/a"), marker_ids=ids)
        s.contig(f"dup_{i}", 8_000, 40.0, taxon="diatom", tiara=("eukarya", "n/a"), marker_ids=ids,
                 copy_of=f"long_{i}", divergence=divergence)
    s.n_markers = 100
    return s


def test_identical_marker_copies_count_once(tmp_root):
    r = _redundant_scenario(0.0).run(tmp_root, "--rrna", str(_rrna(tmp_root, "c_0")))
    m = r["markers"]
    assert m["duplicated"] == 8 and m["duplication"] == 8.0
    assert m["duplication_identical_copies"] == 8.0
    assert m["duplication_haplotig_like"] == 0.0        # full depth: not haplotigs
    assert m["duplication_effective"] == 0.0
    # the tier uses raw duplication (8%): MQ until the copies are removed; on effective, HQ
    assert r["tier"] == "MQ", r["reasons"]
    eff = tmp_root / "eff" / "p.json"
    eff.parent.mkdir(parents=True)
    eff.write_text('{"tier_duplication": "effective"}')
    assert _redundant_scenario(0.0).run(tmp_root / "eff", "--rrna", str(_rrna(tmp_root / "eff", "c_0")),
                                        "--config", str(eff))["tier"] == "HQ"
    with open(r["_out"] / "summary.tsv") as fh:
        row = dict(zip(*(line.rstrip("\n").split("\t") for line in fh)))
    assert row["duplication_identical_copies"] == "8.0" and row["duplication_effective"] == "0.0"


def test_near_identical_copies_count_once_but_diverged_ones_do_not(tmp_root):
    m = _redundant_scenario(0.005).run(tmp_root / "a")["markers"]   # 99.5% identity
    assert m["duplication_identical_copies"] == 8.0
    m = _redundant_scenario(0.05).run(tmp_root / "b")["markers"]    # 95%: a paralog
    assert m["duplication_identical_copies"] == 0.0
    assert m["duplication_effective"] == 8.0


def test_identical_copy_rule_can_be_switched_off(tmp_root):
    cfg = tmp_root / "p.json"
    cfg.parent.mkdir(parents=True, exist_ok=True)
    cfg.write_text('{"collapse_identical_copies": false}')
    m = _redundant_scenario(0.0).run(tmp_root, "--config", str(cfg))["markers"]
    assert m["duplication_identical_copies"] == 0.0
    assert m["duplication_effective"] == 8.0


def test_marker_on_two_unrelated_contigs_stays_duplicated(tmp_root):
    # the two-algae case: copies on contigs of different organisms never match
    s = Scenario()
    for i in range(30):
        s.contig(f"c_{i}", 300_000, 40.0, taxon="diatom", tiara=("eukarya", "n/a"), markers=3)
    for i in range(6):
        s.contig(f"x_{i}", 50_000, 40.0, taxon="diatom", tiara=("eukarya", "n/a"), marker_ids=[f"m{i:04d}"])
    s.n_markers = 100
    m = s.run(tmp_root)["markers"]
    assert m["duplicated"] == 6
    assert m["duplication_identical_copies"] == 0.0
    assert m["duplication_effective"] == 6.0
def _haplotig_bin(n_hap):
    s = Scenario()
    for i in range(30):
        s.contig(f"c_{i}", 300_000, 40.0, taxon="diatom", tiara=("eukarya", "n/a"), markers=31)
    for i in range(n_hap):
        ids = [f"m{950 + i:04d}"]
        s.contig(f"hapA_{i}", 50_000, 20.0, taxon="diatom", tiara=("eukarya", "n/a"), marker_ids=ids)
        s.contig(f"hapB_{i}", 50_000, 19.0, taxon="diatom", tiara=("eukarya", "n/a"), marker_ids=ids)
    s.n_markers = 1000
    return s


def test_tier_uses_raw_duplication_by_default(tmp_root):
    # over 90% complete, about 7% duplicated, all of it haplotig-like: effective 0%
    s = _haplotig_bin(70)
    r = s.run(tmp_root, "--rrna", str(_rrna(tmp_root, "c_0")))
    m = r["markers"]
    assert m["completeness"] >= 90 and 5 < m["duplication"] < 10 and m["duplication_effective"] == 0.0
    assert m["duplication_tier"] == m["duplication"]
    assert r["tier_duplication_basis"] == "raw"
    assert r["tier"] == "MQ"                     # raw 7% is over the 5% HQ line
    assert r["hq_markers"] is False
    assert m["strict_score"] == round(m["completeness"] - 5 * m["duplication"], 2)

    cfg = tmp_root / "eff.json"
    cfg.write_text('{"tier_duplication": "effective"}')
    r2 = s.run(tmp_root / "eff", "--rrna", str(_rrna(tmp_root, "c_0")), "--config", str(cfg))
    assert r2["markers"]["duplication_tier"] == 0.0
    assert r2["tier"] == "HQ"


def test_bad_tier_duplication_value_rejected(tmp_root):
    import pytest
    from euk_qc.params import Params
    with pytest.raises(ValueError):
        Params(tier_duplication="smallest")


def test_reference_markers_and_eukcc_reported_not_graded(tmp_root):
    s = clean_alga(completeness=95)
    root = tmp_root
    s.write(root)
    # a eukaryota_odb12-like table: 10 of 20 markers on bin contigs, one on two contigs
    ref = root / "ref_table.tsv"
    rows = ["# BUSCO-like", ]
    for i in range(20):
        m = f"e{i:03d}"
        if i < 10:
            rows.append(f"{m}\tComplete\talg_{i}\t10\t900\t+\t50\t300")
        else:
            rows.append(f"{m}\tMissing")
    rows.append("e000\tDuplicated\talg_20\t10\t900\t+\t50\t300")
    rows[1] = rows[1].replace("Complete", "Duplicated")
    ref.write_text("\n".join(rows) + "\n")
    ek = root / "eukcc.tsv"
    ek.write_text("bin\tcompleteness\tcontamination\tncbi_lng\tncbi_lng_names\n"
                  "bin1.fa\t88.1\t1.5\t1-2759-3041\tEukaryota-Chlorophyta\n")
    r = s.run(root, "--rrna", str(_rrna(root)), "--reference-markers", str(ref), "--eukcc", str(ek))
    assert r["tier"] == "HQ"
    assert r["reference_markers"]["completeness"] == 50.0
    assert r["reference_markers"]["duplication"] == 5.0
    assert r["eukcc"]["completeness"] == 88.1 and r["eukcc"]["contamination"] == 1.5
    assert r["eukcc"]["lineage"] == "Eukaryota-Chlorophyta"
    summary = (root / "out" / "summary.tsv").read_text().splitlines()
    head, row = summary[0].split("\t"), summary[1].split("\t")
    rec = dict(zip(head, row))
    assert rec["eukcc_completeness"] == "88.1" and rec["reference_completeness"] == "50.0"
    assert rec["missing_rrna"] == "" and rec["hq_markers"] == "True"
    assert rec["duplication_tier"] == rec["duplication"]


def test_eukcc_bad_quality_flagged(tmp_root):
    ek = tmp_root / "bad_quality.tsv"
    ek.write_text("bin\tcompleteness\tcontamination\tncbi_lng\tncbi_lng_names\n"
                  "bin1\t40\t0\tNA\tNA\n")
    r = clean_alga(completeness=95).run(tmp_root, "--eukcc", str(ek))
    assert r["eukcc"]["bad_quality"] is True and r["eukcc"]["lineage"] == ""
    assert any(f.startswith("eukcc_bad_quality") for f in r["flags"])


def test_bacterial_bin_rejected_as_not_eukaryote(tmp_root):
    s = Scenario()
    for i in range(20):
        s.contig(f"b_{i}", 200_000, 30.0, taxon="ecoli", tiara=("bacteria", "n/a"), markers=1)
    s.contig("e_0", 50_000, 30.0, taxon="chlamy", tiara=("eukarya", "n/a"), markers=1)
    r = s.run(tmp_root)
    assert r["tier"] == "rejected"
    assert any("not a eukaryote bin" in x for x in r["reasons"])


def test_non_algal_protist_called(tmp_root):
    s = Scenario()
    # a fungus-like heterotroph is a host clade, so use a non-host, non-algal phylum
    s_lin = "d__Eukaryota;Sar;Alveolata;p__Ciliophora;c__Oligohymenophorea"
    for i in range(30):
        s.contig(f"c_{i}", 300_000, 30.0, taxon="ciliate", tiara=("eukarya", "n/a"), markers=2)
    import conftest
    conftest.LINEAGES["ciliate"] = s_lin
    try:
        r = s.run(tmp_root)
    finally:
        del conftest.LINEAGES["ciliate"]
    assert r["alga_call"] == "not_algal"


def test_short_contigs_dropped(tmp_root):
    s = clean_alga(completeness=60)
    s.contig("tiny", 600, 30.0, taxon="ecoli")
    r = s.run(tmp_root)
    assert r["_contigs"]["tiny"] == "short"
    assert r["removed_short_bp"] == 600


def test_summary_tsv_has_every_column(tmp_root):
    s = clean_alga()
    r = s.run(tmp_root)
    lines = (r["_out"] / "summary.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    assert len(lines) == 2
    assert len(lines[1].split("\t")) == len(header)
    assert (r["_out"] / "params.json").exists()


def test_output_is_deterministic(tmp_root):
    a = clean_alga(completeness=70).run(tmp_root / "a")
    b = clean_alga(completeness=70).run(tmp_root / "b")
    ta = (a["_out"] / "bin1.contigs.tsv").read_text()
    tb = (b["_out"] / "bin1.contigs.tsv").read_text()
    assert ta == tb


def test_busco5_metaeuk_region_ids_map_to_contigs(tmp_root):
    s = clean_alga(completeness=95)
    s.busco_regions = True
    r = s.run(tmp_root)
    assert r["markers"]["completeness"] == 95.0
    assert r["markers"]["hits_on_bin"] == r["markers"]["hits_total"] > 0
    assert not any("marker_table_mismatch" in f for f in r["flags"])


def test_single_organelle_locus_on_tiara_nuclear_contig_stays_nuclear(tmp_root):
    s = clean_alga(completeness=60)
    # a NUPT-like contig: Tiara says nuclear, one locus hits a plastid-encoded protein
    s.contig("nupt_1", 2_000_000, 30.0, taxon="chlamy_cp", loci=1, tiara=("eukarya", "n/a"),
             pident=85.0)
    r = s.run(tmp_root)
    assert r["_contigs"]["nupt_1"] != "plastid"
    assert r["_contigs"]["cp_1"] == "plastid"


def test_unknown_only_labels_are_unconfirmed_not_rejected(tmp_root):
    from conftest import Scenario
    s = Scenario()
    for i in range(10):
        s.contig(f"u_{i}", 300_000, 30.0, tiara=("unknown", "n/a"), markers=6)
    r = s.run(tmp_root)
    assert any("unconfirmed" in x for x in r["reasons"])
    assert not any("not a eukaryote bin" in x for x in r["reasons"])


def test_colliding_contig_ids_across_bins_are_refused(tmp_root):
    from euk_qc.cli import main
    a = clean_alga("binA")
    b = clean_alga("binB")
    a.write(tmp_root / "a")
    b.write(tmp_root / "b")
    rc = main(["run", "--bins", str(tmp_root / "a" / "bins"), str(tmp_root / "b" / "bins"),
               "--out", str(tmp_root / "out")])
    assert rc == 2


def test_duplicate_bin_names_are_refused(tmp_root):
    from euk_qc.cli import main
    a = clean_alga()
    a.write(tmp_root / "a")
    b = clean_alga()
    for i in range(len(b.contigs)):
        cid, *rest = b.contigs[i]
        b.contigs[i] = (cid + "_s2", *rest)
    b.write(tmp_root / "b")
    rc = main(["run", "--bins", str(tmp_root / "a" / "bins"), str(tmp_root / "b" / "bins"),
               "--out", str(tmp_root / "out")])
    assert rc == 2


def test_single_locus_plastid_fragment_not_called_nuclear_by_tiara_is_plastid(tmp_root):
    s = clean_alga(completeness=60)
    s.contig("cpfrag", 5_000, 30.0, taxon="chlamy_cp", loci=1, tiara=("bacteria", "n/a"), pident=85.0)
    s.contig("cpfrag2", 5_000, 30.0, taxon="chlamy_cp", loci=1, pident=85.0)
    r = s.run(tmp_root)
    assert r["_contigs"]["cpfrag"] == "plastid"
    assert r["_contigs"]["cpfrag2"] == "plastid"


def test_diatom_bin_lineage_skips_the_missing_kingdom_rank(tmp_root):
    # F1: NCBI gives Stramenopiles no kingdom; the bin lineage must still reach class
    s = Scenario()
    for i in range(10):
        s.contig(f"ph_{i}", 400_000, 30.0, taxon="diatom", tiara=("eukarya", "n/a"), markers=8)
    r = s.run(tmp_root / "pure")
    assert r["lineage"] == "d__Eukaryota;p__Bacillariophyta;c__Bacillariophyceae"
    # one small green contig must not give the diatom a kingdom
    s.contig("green_1", 30_000, 30.0, taxon="chlamy", tiara=("eukarya", "n/a"))
    r = s.run(tmp_root / "green")
    assert r["lineage"] == "d__Eukaryota;p__Bacillariophyta;c__Bacillariophyceae"


def test_bin_lineage_stops_where_no_taxon_holds_a_majority(tmp_root):
    s = Scenario()
    for i in range(4):
        s.contig(f"ch_{i}", 300_000, 30.0, taxon="chlamy", tiara=("eukarya", "n/a"))
        s.contig(f"os_{i}", 300_000, 30.0, taxon="ostreo", tiara=("eukarya", "n/a"))
    r = s.run(tmp_root)
    assert r["lineage"] == "d__Eukaryota;k__Viridiplantae;p__Chlorophyta"


def test_contigs_resolved_only_to_domain_do_not_vote_in_the_lineage(tmp_root):
    # PC rule (replaces main's #42 test): domain-only contigs carry no vote below the domain, so
    # they no longer hide a class the named contigs agree on (main's rule cut 25 PC bins short).
    s = Scenario()
    for i in range(9):
        s.contig(f"eu_{i}", 300_000, 30.0, taxon="euk_only", tiara=("eukarya", "n/a"))
    s.contig("ch_0", 300_000, 30.0, taxon="chlamy", tiara=("eukarya", "n/a"))
    r = s.run(tmp_root)
    assert r["lineage"] == "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Chlorophyceae"


def test_skipped_rank_drops_the_contigs_that_named_it(tmp_root):
    # PC rule (replaces main's #42 test): when most bp has no kingdom, the green contigs that named
    # one leave the vote, so they cannot block the diatom-and-haptophyte majority below it.
    s = Scenario()
    for i in range(7):
        s.contig(f"ph_{i}", 300_000, 30.0, taxon="diatom", tiara=("eukarya", "n/a"))
    for i in range(5):
        s.contig(f"hp_{i}", 300_000, 30.0, taxon="hapto", tiara=("eukarya", "n/a"))
    for i in range(8):
        s.contig(f"ch_{i}", 300_000, 30.0, taxon="chlamy", tiara=("eukarya", "n/a"))
    r = s.run(tmp_root)
    assert r["lineage"] == "d__Eukaryota;p__Bacillariophyta;c__Bacillariophyceae"


def test_solver_circ_name_token_marks_a_circle(tmp_root):
    # F2: a cyanobacteria-like contig is a plastid only when circular or deep; here only the
    # solver's _circ name token says it is circular (same depth as the nucleus)
    s = clean_alga(completeness=80)
    s.contig("b1_c40_len120000_circ", 120_000, 30.0, taxon="synecho", pident=70.0)
    r = s.run(tmp_root)
    assert r["_contigs"]["b1_c40_len120000_circ"] == "plastid"
    row = next(l for l in (r["_out"] / "bin1.contigs.tsv").read_text().splitlines()
               if l.startswith("b1_c40_len120000_circ\t"))
    assert row.split("\t")[3] == "1"


def test_rerun_into_the_same_folder_removes_stale_fasta(tmp_root):
    # F4: the second run has no plastid; the first run's plastid FASTA must not survive
    s = clean_alga(completeness=80)
    out = s.run(tmp_root)["_out"]
    assert (out / "bin1.plastid.fa").exists()
    (out / "my_notes.fa").write_text(">x\nACGT\n", encoding="utf-8")
    s.contigs = [c for c in s.contigs if c[0] != "cp_1"]
    s.hits = [h for h in s.hits if h[0] != "cp_1"]
    s.tiara.pop("cp_1")
    s.run(tmp_root)
    assert not (out / "bin1.plastid.fa").exists()
    assert (out / "bin1.nuclear.fa").exists()
    assert (out / "my_notes.fa").exists()
    s.run(tmp_root, "--no-fasta")
    assert not (out / "bin1.nuclear.fa").exists()


def test_redundant_copies_are_flagged_not_regraded(tmp_root):
    r = _redundant_scenario(0.0).run(tmp_root, "--rrna", str(_rrna(tmp_root, "c_0")))
    assert not any(f.startswith("redundant_copies") for f in r["flags"])   # 8% < 10% default
    cfg = tmp_root / "flag.json"
    cfg.write_text('{"redundant_copies_flag": 5}')
    r = _redundant_scenario(0.0).run(tmp_root / "b", "--rrna", str(_rrna(tmp_root, "c_0")), "--config", str(cfg))
    assert any(f.startswith("redundant_copies: 8.0%") for f in r["flags"])
    assert r["tier"] == "MQ"            # raw duplication 8%: the copies count until removed
