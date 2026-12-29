"""Grading a bin on a BUSCO set that does not fit its lineage (batch 1: a whole
Cyanidioschyzon genome read 48.6% on stramenopiles_odb12.2): euk_qc records the set each
bin was graded on and flags a mismatch; scan-markers picks the red algal set for a red
alga once it is given, and warns when its sets are filtered differently."""

from __future__ import annotations

import csv

import pytest

import conftest
from conftest import Scenario
from euk_qc.cli import main
from euk_qc.core import marker_set_fit, set_stem
from euk_qc.params import Params
from euk_qc.readers import read_busco_table
from test_scan_markers import env, make_lineage, scan  # noqa: F401

RED = "d__Eukaryota;p__Rhodophyta;c__Bangiophyceae;g__Cyanidioschyzon"


class Graded(Scenario):
    """A scenario whose marker table names the set it was made with, as scan-markers writes it."""

    def __init__(self, *a, lineage_set=None, **kw):
        super().__init__(*a, **kw)
        self.lineage_set = lineage_set

    def write(self, root):
        out = super().write(root)
        if self.lineage_set:
            t = root / "full_table.tsv"
            t.write_text(f"# BUSCO-style table written by euk_qc scan-markers (bm-scg-m4), lineage "
                         f"{self.lineage_set}, {self.n_markers} markers\n" + t.read_text())
        return out


def alga(taxon, lineage_set, completeness=60):
    s = Graded(lineage_set=lineage_set)
    for i in range(20):
        s.contig(f"alg_{i}", 250_000, 30.0, taxon=taxon, tiara=("eukarya", "n/a"),
                 markers=completeness // 20, pident=55.0)
    return s


@pytest.fixture
def red(monkeypatch):
    monkeypatch.setitem(conftest.LINEAGES, "cyanidio", RED)


def test_red_alga_on_a_diatom_set_is_flagged(tmp_root, red):
    r = alga("cyanidio", "stramenopiles_odb12.2", completeness=48).run(tmp_root)
    assert r["marker_set"] == "stramenopiles_odb12.2"
    assert r["lineage"].startswith("d__Eukaryota;p__Rhodophyta")
    flag = [f for f in r["flags"] if f.startswith("marker_set_mismatch")]
    assert flag and "Rhodophyta" in flag[0] and "rhodophyta_odb12" in flag[0]
    assert r["tier"] == "LQ"                     # the flag explains the tier; it does not change it
    row, = csv.DictReader(open(r["_out"] / "summary.tsv"), delimiter="\t")
    assert row["marker_set"] == "stramenopiles_odb12.2"
    assert "marker_set_mismatch" in row["flags"]
    cols = list(row)                           # appended, so readers that count columns still work
    assert cols.index("marker_set") == cols.index("duplication_identical_copies") + 1


def test_red_alga_on_the_red_set_is_not_flagged(tmp_root, red):
    r = alga("cyanidio", "rhodophyta_odb12.2", completeness=96).run(tmp_root)
    assert r["marker_set"] == "rhodophyta_odb12.2"
    assert not any(f.startswith("marker_set_mismatch") for f in r["flags"])
    assert r["tier"] == "MQ"                     # HQ markers; no 18S in this scenario


@pytest.mark.parametrize("taxon,used,flagged", [
    ("chlamy", "chlorophyta_odb12.2", False),
    ("chlamy", "chlorophyceae_odb12.2", False),
    ("chlamy", "rhodophyta_odb12.2", True),
    ("chlamy", "stramenopiles_odb12.2", True),
    ("diatom", "stramenopiles_odb12.2", False),
    ("diatom", "bacillariophyta_odb12.2", False),
    ("diatom", "chlorophyta_odb12.2", True),
    ("diatom", "eukaryota_odb12.2", False),      # eukaryota fits every bin
])
def test_which_sets_fit_which_lineage(tmp_root, taxon, used, flagged):
    r = alga(taxon, used).run(tmp_root)
    assert any(f.startswith("marker_set_mismatch") for f in r["flags"]) is flagged, r["flags"]


def test_table_without_a_set_name_is_not_judged(tmp_root, red):
    r = alga("cyanidio", None).run(tmp_root)    # compleasm full_table.tsv has no header naming it
    assert r["marker_set"] == ""
    assert not any(f.startswith("marker_set_mismatch") for f in r["flags"])


def test_check_can_be_switched_off(tmp_root, red):
    cfg = tmp_root / "params.json"
    cfg.write_text('{"clade_marker_sets": {}}')
    r = alga("cyanidio", "stramenopiles_odb12.2").run(tmp_root, "--config", str(cfg))
    assert not any(f.startswith("marker_set_mismatch") for f in r["flags"])


def test_set_names_are_read_from_busco_compleasm_and_scan_markers_headers(tmp_path):
    heads = {
        "busco": "# BUSCO version is: 5.8.2\n# The lineage dataset is: rhodophyta_odb12 (Creation date: "
                 "2026-05-22, number of genomes: 8, number of BUSCOs: 1591)\n",
        "compleasm": "## lineage: rhodophyta_odb12.2\n",
        "scan": "# BUSCO-style table written by euk_qc scan-markers (bm-scg-m4), lineage "
                "rhodophyta_odb12.2, 1556 markers\n",
    }
    want = {"busco": "rhodophyta_odb12", "compleasm": "rhodophyta_odb12.2", "scan": "rhodophyta_odb12.2"}
    for k, head in heads.items():
        p = tmp_path / f"{k}.tsv"
        p.write_text(head + "# Busco id\tStatus\tSequence\tGene Start\tGene End\tScore\n"
                     "2at2763\tComplete\tc1\t1\t900\t300.0\n4at2763\tMissing\n")
        t = read_busco_table(p)
        assert t.lineage == want[k]
        assert t.markers == {"2at2763", "4at2763"} and len(t.hits) == 1


def test_set_stem_and_fit_rules():
    p = Params()
    assert set_stem("rhodophyta_odb12.2") == set_stem("Rhodophyta_odb12") == set_stem("rhodophyta") == "rhodophyta"
    assert marker_set_fit("stramenopiles_odb12.2", {"Eukaryota", "Rhodophyta"}, p).startswith("marker_set_mismatch")
    assert marker_set_fit("rhodophyta_odb12.2", {"Eukaryota", "Rhodophyta"}, p) is None
    # Trebouxiophyceae is checked before Chlorophyta: the Chlorophyceae set does not fit it
    assert marker_set_fit("chlorophyceae_odb12.2", {"Chlorophyta", "Trebouxiophyceae"}, p)
    assert marker_set_fit("chlorophyta_odb12.2", {"Chlorophyta", "Trebouxiophyceae"}, p) is None
    # no clade named in the table: not judged
    assert marker_set_fit("stramenopiles_odb12.2", {"Eukaryota"}, p) is None
    # a haptophyte has no set of its own: any group's set is a mismatch, eukaryota fits
    assert "no BUSCO set of its own" in marker_set_fit("stramenopiles_odb12.2", {"Eukaryota", "Haptophyta"}, p)
    assert marker_set_fit("eukaryota_odb12.2", {"Eukaryota", "Haptophyta"}, p) is None


# ------------------------------------------------------------- scan-markers with a red set

def test_scan_markers_grades_a_red_alga_on_the_red_set(env):  # noqa: F811
    # bin1 carries m0..m7. The red set holds them; the other two sets hold few of them.
    red_set = make_lineage(env / "busco", "rhodophyta_odb12.2", [f"m{i}" for i in range(9)])
    green = make_lineage(env / "busco", "chlorophyta_odb12.2", ["m0", "m1", "m8", "m9"] + [f"g{i}" for i in range(6)])
    stram = make_lineage(env / "busco", "stramenopiles_odb12.2", ["m0", "m2", "m4"] + [f"s{i}" for i in range(7)])
    rc, out = scan(env, green, stram, red_set)
    assert rc == 0
    rows = {r["bin"]: r for r in csv.DictReader(open(out / "lineages.tsv"), delimiter="\t")}
    assert rows["bin1"]["lineage"] == "rhodophyta_odb12.2"
    assert float(rows["bin1"]["completeness"]) == pytest.approx(100 * 8 / 9, abs=0.01)
    assert float(rows["bin1"]["C_chlorophyta_odb12.2"]) == pytest.approx(20.0)
    assert read_busco_table(out / "bin1.tsv").lineage == "rhodophyta_odb12.2"


def test_scan_markers_warns_when_only_some_sets_have_a_kept_list(env):  # noqa: F811
    green = make_lineage(env / "busco", "chlorophyta_odb12.2", [f"m{i}" for i in range(10)],
                         kept=[f"m{i}" for i in range(10)])
    red_set = make_lineage(env / "busco", "rhodophyta_odb12.2", [f"m{i}" for i in range(10)])
    rc, out = scan(env, green, red_set)
    assert rc == 0
    log = (out / "scan_markers.log").read_text()
    assert "chlorophyta_odb12.2 use a bacteria_blind.txt kept list but rhodophyta_odb12.2 do not" in log
    rc, out = scan(env, green, red_set, extra=["--all-markers"])     # no kept list is used: no warning
    assert (out / "scan_markers.log").read_text().count("kept list but") == 1


def _ref_table(root, n_found, n=20):
    rows = ["# BUSCO-like"]
    for i in range(n):
        rows.append(f"e{i:03d}\tComplete\talg_{i}\t10\t900\t+\t50\t300" if i < n_found else f"e{i:03d}\tMissing")
    p = root / "ref_table.tsv"
    p.write_text("\n".join(rows) + "\n")
    return p


@pytest.mark.parametrize("with_ref,switch", [(True, True), (True, False), (False, True)])
def test_haptophyte_on_a_stramenopile_set_is_tiered_on_eukaryota(tmp_root, with_ref, switch):
    """Mock v2: a Diacronema bin with 80% of its genome read 57% on stramenopiles_odb12.2 (the whole
    genome reads 65% there and 98% on eukaryota). With a eukaryota reference table the tier uses it."""
    extra = ["--reference-markers", str(_ref_table(tmp_root, 19))] if with_ref else []
    if not switch:
        cfg = tmp_root / "params.json"
        cfg.write_text('{"tier_on_reference_without_set": false}')
        extra += ["--config", str(cfg)]
    r = alga("hapto", "stramenopiles_odb12.2", completeness=40).run(tmp_root, *extra)
    assert any("no BUSCO set of its own" in f for f in r["flags"]), r["flags"]
    if with_ref and switch:
        assert r["tier_basis"] == "reference" and r["tier"] == "MQ"    # 95%, no 18S in the scenario
        assert any(f.startswith("tier_on_reference_set: Haptophyta") for f in r["flags"])
    else:
        assert r["tier_basis"] == "raw" and r["tier"] == "LQ"


def test_red_alga_is_not_tiered_on_eukaryota(tmp_root, red):
    """A lineage with a set of its own keeps it (and its kept lists), reference table or not."""
    r = alga("cyanidio", "stramenopiles_odb12.2", completeness=40).run(
        tmp_root, "--reference-markers", str(_ref_table(tmp_root, 19)))
    assert r["tier_basis"] == "raw" and r["tier"] == "LQ"
