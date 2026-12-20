"""Relative completeness: grading a bin on the genes its lineage's finished genomes all carry
(keptlists.py). Finished Cyanidiophyceae genomes score 85 to 95% on rhodophyta_odb12.2 and
Bangiales 66 to 70%, because the set's genes are not all present in those lineages; on the
kept list they score 98 to 100% (research/completeness-ceiling in the project)."""

from __future__ import annotations

import csv
import json

import pytest

import conftest
from euk_qc.keptlists import DEFAULT_DIR, KeptList, load_kept_lists, pick_kept_list, read_kept_list
from euk_qc.params import Params
from euk_qc.readers import read_busco_table
from test_marker_sets import Graded

CYAN = "d__Eukaryota;p__Rhodophyta;c__Cyanidiophyceae;o__Galdieriales;g__Galdieria"
FLOR = "d__Eukaryota;p__Rhodophyta;c__Florideophyceae;o__Gracilariales;g__Gracilaria"
KEPT = [f"m{i:04d}" for i in range(80)]           # the lineage carries 80 of the set's 100 genes


@pytest.fixture
def reds(monkeypatch):
    monkeypatch.setitem(conftest.LINEAGES, "galdieria", CYAN)
    monkeypatch.setitem(conftest.LINEAGES, "gracilaria", FLOR)


def write_list(folder, clade, rank, refs, ids=KEPT, marker_set="rhodophyta_odb12.2"):
    folder.mkdir(parents=True, exist_ok=True)
    p = folder / f"{clade.lower()}.{marker_set}.txt"
    p.write_text(f"# clade: {clade}\n# rank: {rank}\n# set: {marker_set}\n"
                 f"# refs: {','.join(f'GCA_{i:09d}.1' for i in range(refs))}\n" + "\n".join(ids) + "\n")
    return p


def config(root, lists, **kw):
    p = root / "params.json"
    p.write_text(json.dumps({"kept_lists_dir": str(lists), "relative_min_markers": 50,
                             "hq_requires_rrna": False, **kw}))
    return ["--config", str(p)]


def red_bin(taxon="galdieria", n_markers=80, lineage_set="rhodophyta_odb12.2"):
    """20 contigs, each with n_markers / 20 markers, numbered from m0000: a whole genome of a
    lineage that carries only m0000..m0079 of the set's 100 genes when n_markers is 80."""
    s = Graded(lineage_set=lineage_set)
    for i in range(20):
        s.contig(f"alg_{i}", 250_000, 30.0, taxon=taxon, tiara=("eukarya", "n/a"),
                 markers=n_markers // 20, pident=55.0)
    return s


def test_calibrated_list_sets_the_tier(tmp_root, reds):
    lists = tmp_root / "lists"
    write_list(lists, "Cyanidiophyceae", "class", refs=6)
    r = red_bin().run(tmp_root, *config(tmp_root, lists))
    assert r["markers"]["completeness"] == 80.0           # raw: the whole set
    assert r["relative_completeness"] == 100.0
    assert r["relative_list"] == "Cyanidiophyceae.rhodophyta_odb12.2" and r["relative_refs"] == 6
    assert r["tier"] == "HQ" and r["tier_basis"] == "relative"
    assert any(f.startswith("tier_on_relative_completeness") and "raw 80.0%" in f for f in r["flags"])
    row, = csv.DictReader(open(r["_out"] / "summary.tsv"), delimiter="\t")
    assert row["completeness"] == "80.0"                  # the raw score stays in its column
    assert (row["relative_completeness"], row["relative_refs"], row["tier_basis"]) == ("100.0", "6", "relative")
    cols = list(row)
    i = cols.index("relative_completeness")
    assert cols[i:i + 4] == ["relative_completeness", "relative_list", "relative_refs", "tier_basis"]


def test_list_ids_match_a_table_without_the_taxid_suffix(tmp_root, reds):
    """The packaged lists say 1000at2763 (compleasm); scan-markers tables say 1000."""
    lists = tmp_root / "lists"
    write_list(lists, "Cyanidiophyceae", "class", refs=6, ids=[f"{m}at2763" for m in KEPT])
    r = red_bin().run(tmp_root, *config(tmp_root, lists))
    assert r["relative"]["markers_total"] == 80
    assert r["relative_completeness"] == 100.0 and r["tier_basis"] == "relative"


def test_partial_bin_moves_up_a_tier(tmp_root, reds):
    lists = tmp_root / "lists"
    write_list(lists, "Cyanidiophyceae", "class", refs=6)
    r = red_bin(n_markers=40).run(tmp_root, *config(tmp_root, lists))   # half the lineage's genes
    assert (r["markers"]["completeness"], r["relative_completeness"]) == (40.0, 50.0)
    assert r["tier"] == "MQ"                               # LQ on raw


def test_too_few_references_is_reported_not_tiered(tmp_root, reds):
    lists = tmp_root / "lists"
    write_list(lists, "Cyanidiophyceae", "class", refs=2)
    r = red_bin().run(tmp_root, *config(tmp_root, lists))
    assert r["relative_completeness"] == 100.0
    assert r["tier"] == "MQ" and r["tier_basis"] == "raw"  # 80% raw: MQ
    assert any(f.startswith("relative_completeness_uncalibrated") and "2 reference" in f for f in r["flags"])


def test_too_few_markers_left_is_not_tiered(tmp_root, reds):
    lists = tmp_root / "lists"
    write_list(lists, "Cyanidiophyceae", "class", refs=6)
    r = red_bin().run(tmp_root, *config(tmp_root, lists, relative_min_markers=300))
    assert r["tier_basis"] == "raw" and r["tier"] == "MQ"
    assert any("leaves only 80" in f for f in r["flags"])


def test_tiering_can_be_switched_off(tmp_root, reds):
    lists = tmp_root / "lists"
    write_list(lists, "Cyanidiophyceae", "class", refs=6)
    r = red_bin().run(tmp_root, *config(tmp_root, lists, relative_tiering=False))
    assert r["relative_completeness"] == 100.0 and r["tier"] == "MQ" and r["tier_basis"] == "raw"


def test_list_for_another_set_version_is_not_used(tmp_root, reds):
    lists = tmp_root / "lists"
    write_list(lists, "Cyanidiophyceae", "class", refs=6, marker_set="rhodophyta_odb12")
    r = red_bin().run(tmp_root, *config(tmp_root, lists))  # odb12 and odb12.2 ids differ
    assert r["relative_completeness"] is None and r["tier_basis"] == "raw"
    assert any(f.startswith("lineage_ceiling_unknown") for f in r["flags"])


def test_deepest_calibrated_list_wins(tmp_root, reds):
    lists = tmp_root / "lists"
    write_list(lists, "Cyanidiophyceae", "class", refs=6, ids=KEPT[:60] + [f"m{i:04d}" for i in range(80, 100)])
    write_list(lists, "Galdieriales", "order", refs=4)
    r = red_bin().run(tmp_root, *config(tmp_root, lists))
    assert r["relative_list"] == "Galdieriales.rhodophyta_odb12.2" and r["relative_completeness"] == 100.0


def test_uncalibrated_order_list_falls_back_to_the_class(tmp_root, reds):
    lists = tmp_root / "lists"
    write_list(lists, "Cyanidiophyceae", "class", refs=6)
    write_list(lists, "Galdieriales", "order", refs=2, ids=KEPT[:70])
    r = red_bin().run(tmp_root, *config(tmp_root, lists))
    assert r["relative_list"] == "Cyanidiophyceae.rhodophyta_odb12.2" and r["tier_basis"] == "relative"


def test_red_alga_without_a_list_is_flagged(tmp_root, reds):
    lists = tmp_root / "lists"
    write_list(lists, "Cyanidiophyceae", "class", refs=6)
    r = red_bin("gracilaria", n_markers=100).run(tmp_root, *config(tmp_root, lists))
    assert r["relative_completeness"] is None and r["tier"] == "HQ" and r["tier_basis"] == "raw"
    assert any(f.startswith("lineage_ceiling_unknown") and "Rhodophyta" in f for f in r["flags"])


def test_green_alga_is_unchanged(tmp_root):
    r = conftest.clean_alga().run(tmp_root)               # packaged lists are red algal only
    assert r["relative_completeness"] is None and r["relative_list"] == ""
    assert not any(f.startswith(("lineage_ceiling_unknown", "relative_", "tier_on_relative"))
                   for f in r["flags"])
    assert r["tier_basis"] == "raw"


def test_packaged_lists():
    lists = {(k.clade, k.grader): k for k in load_kept_lists() if k.marker_set == "rhodophyta_odb12.2"}
    assert set(lists) == {(c, g) for c in ("Cyanidiophyceae", "Galdieriales", "Cyanidiales", "Bangiales")
                          for g in ("bm-scg-m4", "compleasm")}
    assert {c: len(k.refs) for (c, g), k in lists.items() if g == "compleasm"} == {
        "Cyanidiophyceae": 6, "Galdieriales": 4, "Cyanidiales": 2, "Bangiales": 3}
    assert {(c, g): len(k.markers) for (c, g), k in lists.items()} == {
        ("Cyanidiophyceae", "compleasm"): 1205, ("Galdieriales", "compleasm"): 1366,
        ("Cyanidiales", "compleasm"): 1313, ("Bangiales", "compleasm"): 976,
        ("Cyanidiophyceae", "bm-scg-m4"): 757, ("Galdieriales", "bm-scg-m4"): 832,
        ("Cyanidiales", "bm-scg-m4"): 1318, ("Bangiales", "bm-scg-m4"): 794}
    assert all(m.isdigit() for k in lists.values() for m in k.markers)     # ids kept without "at2763"
    for g in ("bm-scg-m4", "compleasm"):   # the class list is what the order lists of its members share
        assert lists[("Cyanidiophyceae", g)].markers == \
            lists[("Galdieriales", g)].markers & lists[("Cyanidiales", g)].markers
    p = Params()
    for g in ("bm-scg-m4", "compleasm"):
        k, cal = pick_kept_list(load_kept_lists(), "rhodophyta_odb12.2",
                                {"Rhodophyta", "Cyanidiophyceae", "Cyanidiales"}, p.relative_min_refs, g)
        assert (k.clade, k.grader, cal) == ("Cyanidiophyceae", g, True)   # Cyanidiales: 2 references only
    k, cal = pick_kept_list(load_kept_lists(), "Rhodophyta_odb12.2", {"Bangiales"}, 3, "bm-scg-m4")
    assert (k.clade, k.grader, cal) == ("Bangiales", "bm-scg-m4", True)
    assert pick_kept_list(load_kept_lists(), "rhodophyta_odb12", {"Bangiales"}, 3, "compleasm") == (None, False)
    assert pick_kept_list(load_kept_lists(), "rhodophyta_odb12.2", {"Bangiales"}, 3, "") == (None, False)


# Scanner lists for other groups (patch 0004): clade, set, references, genes
OTHER_LISTS = {
    ("Mamiellophyceae", "chlorophyta_odb12.2"): (6, 820),
    ("Trebouxiophyceae", "chlorophyta_odb12.2"): (6, 750),
    ("Trebouxiophyceae", "trebouxiophyceae_odb12.2"): (6, 1679),
    ("Chlorellales", "trebouxiophyceae_odb12.2"): (3, 2044),
    ("Bacillariophyta", "stramenopiles_odb12.2"): (6, 451),
    ("Eustigmatophyceae", "stramenopiles_odb12.2"): (2, 601),
    ("Pelagophyceae", "stramenopiles_odb12.2"): (2, 510),
}


def test_packaged_lists_for_other_groups():
    other = {(k.clade, k.marker_set): k for k in load_kept_lists() if k.marker_set != "rhodophyta_odb12.2"}
    assert {key: (len(k.refs), len(k.markers)) for key, k in other.items()} == OTHER_LISTS
    assert all(k.grader == "bm-scg-m4" for k in other.values())     # compleasm reaches 95% here unaided
    assert all(m.isdigit() for k in other.values() for m in k.markers)
    p = Params()
    k, cal = pick_kept_list(load_kept_lists(), "chlorophyta_odb12.2",
                            {"Chlorophyta", "Mamiellophyceae"}, p.relative_min_refs, "bm-scg-m4")
    assert (k.clade, cal) == ("Mamiellophyceae", True)
    k, cal = pick_kept_list(load_kept_lists(), "trebouxiophyceae_odb12.2",
                            {"Chlorophyta", "Trebouxiophyceae", "Chlorellales"}, p.relative_min_refs, "bm-scg-m4")
    assert (k.clade, cal) == ("Chlorellales", True)                    # the deeper calibrated list
    k, cal = pick_kept_list(load_kept_lists(), "stramenopiles_odb12.2",
                            {"Stramenopiles", "Pelagophyceae"}, p.relative_min_refs, "bm-scg-m4")
    assert (k.clade, cal) == ("Pelagophyceae", False)                  # two references: shown, not tiered
    assert pick_kept_list(load_kept_lists(), "chlorophyta_odb12.2", {"Mamiellophyceae"}, 3, "compleasm") == (None, False)


@pytest.mark.parametrize("first,grader", [
    ("# BUSCO-style table written by euk_qc scan-markers (bm-scg-m4), lineage rhodophyta_odb12.2, 1556 markers",
     "bm-scg-m4"),
    ("# compleasm version is: 0.2.10", "compleasm"),
    ("# BUSCO version is: 6.1.0", "busco"),
    ("Gene\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tIdentity\tFraction\t"
     "Frameshift events\tBest gene\tCodons", "compleasm"),
    ("# Busco id\tStatus\tSequence", ""),
])
def test_table_names_its_grader(tmp_path, first, grader):
    p = tmp_path / "t.tsv"
    p.write_text(first + "\n1000\tMissing\n")
    assert read_busco_table(p).grader == grader


def test_list_from_another_grader_is_not_used(tmp_root, reds):
    lists = tmp_root / "lists"
    p = write_list(lists, "Cyanidiophyceae", "class", refs=6)
    p.write_text(p.read_text().replace("# set:", "# grader: compleasm\n# set:"))
    r = red_bin().run(tmp_root, *config(tmp_root, lists))      # the scenario's table is scan-markers'
    assert r["relative_completeness"] is None and r["tier_basis"] == "raw"
    assert any(f.startswith("relative_completeness_uncalibrated") and "compleasm" in f for f in r["flags"])
    p.write_text(p.read_text().replace("# grader: compleasm", "# grader: bm-scg-m4"))
    load_kept_lists.cache_clear()
    r = red_bin().run(tmp_root, *config(tmp_root, lists))
    assert r["relative_completeness"] == 100.0 and r["tier_basis"] == "relative"


def test_a_list_must_name_its_clade_and_set(tmp_path):
    p = tmp_path / "x.txt"
    p.write_text("# set: rhodophyta_odb12.2\n1at2763\n")
    with pytest.raises(ValueError, match="clade"):
        read_kept_list(p)
    assert load_kept_lists(str(tmp_path / "missing")) == ()
    assert DEFAULT_DIR.is_dir()
    assert isinstance(read_kept_list(next(DEFAULT_DIR.glob("*.txt"))), KeptList)
