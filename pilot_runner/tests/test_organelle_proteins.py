"""Organelle protein check: DIAMOND hits on organelle contigs overrule a single-marker novelty call."""
import types

from pilot_runner import results


def _job():
    return types.SimpleNamespace(name="RUN1", rank=1, slice="", info={})


def _diamond(tmp_path, rows):
    p = tmp_path / "diamond.tsv"
    p.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
    return p


def _mito_rows(n=6, pident=99.5, taxid=45157):
    # n distinct loci, 300 bp apart, plus a weaker overlapping hit on the first one
    rows = [("binM_c0_len32217_circ", f"NP_{i}", pident, 200, 1 + 300 * i, 240 + 300 * i, 1e-50, 400, taxid)
            for i in range(n)]
    rows.append(("binM_c0_len32217_circ", "XP_other", 60.0, 200, 5, 240, 1e-20, 150, 999))
    return rows


def test_hits_are_read_only_for_organelle_bins(tmp_path):
    p = _diamond(tmp_path, _mito_rows() + [("binX_c3_len500", "NP_9", 100, 100, 1, 300, 0, 200, 1),
                                          ("binM_c1_len900", "NP_8", 99, 20, 1, 60, 0, 50, 1)])
    hits = results.read_organelle_hits(p, ["binM"])
    assert set(hits) == {"binM"}
    assert len(hits["binM"]) == 7            # the 20-residue hit is too short to count


def test_evidence_keeps_one_best_hit_per_locus(tmp_path):
    hits = results.read_organelle_hits(_diamond(tmp_path, _mito_rows()), ["binM"])["binM"]
    ev = results.organelle_protein_evidence(hits)
    assert ev["loci"] == 6 and ev["close"] == 6
    assert ev["taxid"] == "45157" and ev["taxid_loci"] == 6
    assert results.organelle_protein_evidence([]) == {}


def _mito_circle_row(prot):
    summ = {"n_16S_plastid": "1", "n_rbcL": "0", "plastid_novelty": "new_class_or_deeper",
            "plastid_best_identity": "71.55"}
    pls = [{"marker": "16S_plastid", "best_identity": "71.55", "novelty": "new_class_or_deeper"}]
    org = {"file": "binM", "kind": "circle", "category": "mitochondrion", "bp": "32217"}
    return results.bin_row(_job(), "binM", None, summ, pls, results.NoveltyRules(), True, ("HQ", "MQ"),
                           org=org, prot=prot)


def test_plastid_16s_on_mitochondrion_is_not_novelty():
    row = _mito_circle_row(None)
    assert row["plastid_novelty"] == ""
    assert not row["call"].startswith("organelle:new_")
    assert "plastid_16S_on_mitochondrion" in row["needs_review"]


def test_known_organelle_proteins_make_it_known_species(tmp_path):
    hits = results.read_organelle_hits(_diamond(tmp_path, _mito_rows()), ["binM"])["binM"]
    row = _mito_circle_row(results.organelle_protein_evidence(hits))
    assert row["call"] == "organelle:known_species"
    assert "taxid 45157" in row["novelty_basis"]
    assert row["organelle_protein_taxid_loci"] == 6


def test_few_close_loci_only_flag_a_close_relative():
    summ = {"n_rbcL": "1", "plastid_novelty": "new_family_candidate", "plastid_best_identity": "85.63"}
    pls = [{"marker": "rbcL", "best_identity": "85.63", "novelty": "new_family_candidate"}]
    org = {"file": "binP", "kind": "fragment", "category": "plastid", "bp": "84579"}
    prot = {"loci": 49, "close": 6, "taxid": "38275", "taxid_loci": 2, "example": "EP00669_x", "median": 66.1}
    row = results.bin_row(_job(), "binP", None, summ, pls, results.NoveltyRules(), False, ("HQ", "MQ"),
                          org=org, prot=prot)
    assert row["call"] == "organelle:new_family_candidate"
    assert "organelle_protein_close_relative" in row["needs_review"]


def test_closer_hit_with_lower_bit_score_still_counts(tmp_path):
    # one locus: a long 70% hit to a relative outscores a shorter 99% hit to the true species
    rows = [("binM_c0_len9000", "REL", 70.0, 300, 1, 900, 1e-50, 500, 111),
            ("binM_c0_len9000", "TRUE", 99.0, 250, 30, 780, 1e-40, 450, 222)]
    ev = results.organelle_protein_evidence(results.read_organelle_hits(_diamond(tmp_path, rows), ["binM"])["binM"])
    assert ev["loci"] == 1 and ev["taxid"] == "222" and ev["taxid_loci"] == 1


def test_long_hit_does_not_swallow_two_genes(tmp_path):
    rows = [("binM_c0_len9000", "LONG", 60.0, 900, 1, 2700, 1e-90, 900, 1),
            ("binM_c0_len9000", "G1", 99.0, 300, 1, 900, 1e-50, 400, 2),
            ("binM_c0_len9000", "G2", 99.0, 300, 1801, 2700, 1e-50, 400, 2)]
    ev = results.organelle_protein_evidence(results.read_organelle_hits(_diamond(tmp_path, rows), ["binM"])["binM"])
    assert ev["loci"] == 3 and ev["taxid_loci"] == 2


def test_opposite_strands_are_separate_loci(tmp_path):
    rows = [("binM_c0_len9000", "A", 99.0, 300, 1, 900, 0, 400, 2),
            ("binM_c0_len9000", "B", 99.0, 300, 900, 1, 0, 400, 2)]
    ev = results.organelle_protein_evidence(results.read_organelle_hits(_diamond(tmp_path, rows), ["binM"])["binM"])
    assert ev["loci"] == 2


def test_bin_names_containing_c_and_multi_taxids(tmp_path):
    rows = [("ns1_cluster_bin7_c0_len900", "A", 99.0, 300, 1, 900, 0, 400, "5;6"),
            ("ns1_cluster_bin7_c0_len900", "B", 99.0, 300, 1001, 1900, 0, 400, "")]
    hits = results.read_organelle_hits(_diamond(tmp_path, rows), ["ns1_cluster_bin7", "ns1"])
    assert set(hits) == {"ns1_cluster_bin7"}
    ev = results.organelle_protein_evidence(hits["ns1_cluster_bin7"])
    assert ev["loci"] == 2 and ev["close"] == 2 and ev["taxid_loci"] == 1


def test_missing_diamond_file_is_none(tmp_path):
    assert results.read_organelle_hits(tmp_path / "nope.tsv", ["binM"]) is None
    row = _mito_circle_row({"missing": True})
    assert "organelle_protein_check_missing" in row["needs_review"]


def test_few_known_loci_out_of_many_is_not_known():
    assert not results.organelle_known({"loci": 120, "taxid_loci": 8})
    assert results.organelle_known({"loci": 35, "taxid_loci": 28})
    assert not results.organelle_known({"loci": 6, "taxid_loci": 4})


def test_markers_novel_flag_and_basis(tmp_path):
    hits = results.read_organelle_hits(_diamond(tmp_path, _mito_rows()), ["binM"])["binM"]
    summ = {"n_rbcL": "1", "plastid_novelty": "new_genus_candidate", "plastid_best_identity": "88"}
    pls = [{"marker": "rbcL", "best_identity": "88", "novelty": "new_genus_candidate"}]
    org = {"file": "binM", "kind": "fragment", "category": "plastid", "bp": "9000"}
    row = results.bin_row(_job(), "binM", None, summ, pls, results.NoveltyRules(), False, ("HQ", "MQ"),
                          org=org, prot=results.organelle_protein_evidence(hits))
    assert row["call"] == "organelle:known_species"
    assert "organelle_proteins_known_markers_novel" in row["needs_review"]
    assert "markers: organelle:new_genus_candidate" in row["novelty_basis"]


def test_rbcl_keeps_the_plastid_call_on_a_mitochondrion_typed_contig():
    summ = {"n_16S_plastid": "1", "n_rbcL": "1", "plastid_novelty": "new_species_candidate",
            "plastid_best_identity": "96"}
    pls = [{"marker": "16S_plastid", "best_identity": "96", "novelty": "new_species_candidate"}]
    org = {"file": "binM", "kind": "circle", "category": "mitochondrion", "bp": "32217"}
    row = results.bin_row(_job(), "binM", None, summ, pls, results.NoveltyRules(), True, ("HQ", "MQ"), org=org)
    assert row["plastid_novelty"] == "new_species_candidate"
    assert "plastid_16S_on_mitochondrion" not in row["needs_review"]


def test_rejected_is_not_overridden(tmp_path):
    hits = results.read_organelle_hits(_diamond(tmp_path, _mito_rows()), ["binM"])["binM"]
    org = {"file": "binM", "kind": "circle", "category": "mitochondrion", "bp": "32217"}
    row = results.bin_row(_job(), "binM", {"tier": "rejected"}, {}, [], results.NoveltyRules(), True,
                          ("HQ", "MQ"), org=org, prot=results.organelle_protein_evidence(hits))
    assert row["call"] == "rejected"
