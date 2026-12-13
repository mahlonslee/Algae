"""The results report, on synthetic pilot output written in the real formats of euk_qc
(PR 1) and algae_markers (PR 3): their column lists are imported from the packages, so a
renamed column in either breaks these tests rather than the report on the PC."""

import csv
import dataclasses
import json
import os
import subprocess
import sys
import types
from pathlib import Path

import pytest

from conftest import base_config
from pilot_runner import results
from pilot_runner.config import ConfigError, config_from_dict
from pilot_runner.jobs import build_jobs
from pilot_runner.report import write_summary
from pilot_runner.state import STAGES, StateStore

REPO = Path(__file__).resolve().parents[2]
EUK_QC_SRC = REPO / "euk_qc" / "src"
MARKERS_SRC = REPO / "marker_placement" / "src"
SRC = str(Path(__file__).resolve().parents[1] / "src")


def _purge():
    for k in [k for k in sys.modules if k.split(".")[0] in ("algae_markers", "euk_qc")]:
        del sys.modules[k]


@pytest.fixture(autouse=True)
def clean_modules():
    _purge()
    yield
    _purge()


def real_columns():
    sys.path[:0] = [str(EUK_QC_SRC), str(MARKERS_SRC)]
    try:
        from euk_qc.cli import SUMMARY_COLUMNS
        from algae_markers.extract import Locus
        from algae_markers.pipeline import BinSummary
        from algae_markers.place import Placement
        loci_cols = [f.name for f in dataclasses.fields(Locus) if f.name != "sequence"] + ["length", "partial"]
        return (list(SUMMARY_COLUMNS), [f.name for f in dataclasses.fields(BinSummary)],
                [f.name for f in dataclasses.fields(Placement)], loci_cols)
    finally:
        del sys.path[:2]
        _purge()


QC_COLS, BIN_COLS, PL_COLS, LOCUS_COLS = real_columns()


def write_tsv(path: Path, cols, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            unknown = set(r) - set(cols)
            assert not unknown, f"test writes columns the tool does not have: {unknown}"
            w.writerow({c: r.get(c, "") for c in cols})


OST = "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Bathycoccaceae;Ostreococcus;Ostreococcus_tauri"
MANT = "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Mamiellaceae;Mantoniella;Mantoniella_squamata"
CYAN = "Eukaryota;Archaeplastida;Rhodophyta;Rhodophyta_X;Bangiophyceae;Cyanidiales;Cyanidiaceae;Galdieria;Galdieria_sulphuraria"
CORAL = "Eukaryota;Obazoa;Opisthokonta;Metazoa;Anthozoa;Scleractinia;Acroporidae;Acropora;Acropora_sp."
DIATOM = "Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae;Naviculales;Naviculaceae;Navicula;Navicula_sp."


def qc(bin, tier, comp, dup, alga="alga", lineage="", **kw):
    return {"bin": bin, "tier": tier, "completeness": comp, "duplication_effective": dup, "alga_call": alga,
            "lineage": lineage, "input_bp": 30_000_000, "nuclear_bp": 25_000_000, "plastid_bp": 70_000,
            "removed_prokaryote_bp": 3_000_000, "removed_host_bp": 0, "removed_foreign_eukaryote_bp": 0,
            "chimera": "pass", "host_veto": "", **kw}


def placement(locus, marker, ident, ref_lin, novelty, tree_lin="", support="", flags=""):
    return {"locus_id": locus, "marker": marker, "query_length": 1700, "n_hits": 50, "best_ref": "REF|x",
            "best_identity": ident, "best_ref_lineage": ref_lin, "blast_lineage": ref_lin,
            "novelty": novelty, "tree_lineage": tree_lin or ref_lin, "tree_support": support, "flags": flags}


def locus(locus_id, bin, marker):
    return {"locus_id": locus_id, "bin": bin, "marker": marker, "contig": "c1", "start": 1, "end": 1700}


def write_job(root: Path, qcs, bins, pls, loci):
    write_tsv(root / "qc" / "euk_qc" / "summary.tsv", QC_COLS, qcs)
    write_tsv(root / "placement" / "bins.tsv", BIN_COLS, bins)
    write_tsv(root / "placement" / "placements.tsv", PL_COLS, pls)
    write_tsv(root / "placement" / "loci.tsv", LOCUS_COLS, loci)


SHORTLIST = [
    # rank, acc, slice, dominant_genus, habitat
    (1, "SRR0000001", "E_positive_control", "Ostreococcus", "marine"),
    (2, "SRR0000002", "A_coverage_ready", "Galdieria", "acid_hot"),
    (3, "SRR0000003", "A_coverage_ready", "Acropora", "coral"),
    (4, "SRR0000004", "C_habitat_explore", "Navicula", "pond"),
]


def setup(tmp: Path, **report):
    raw = base_config(tmp)
    sl = tmp / "shortlist.csv"
    with open(sl, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "acc", "slice", "gbp_total", "librarylayout", "dominant_genus", "habitat"])
        for r in SHORTLIST:
            w.writerow([r[0], r[1], r[2], 5.0, "PAIRED", r[3], r[4]])
    raw["paths"]["shortlist"] = str(sl)
    raw["paths"]["markers_src"] = str(MARKERS_SRC)
    raw["report"] = {"after_each_job": False, **report}
    raw["coassembly"] = [{"name": "pond set", "runs": ["SRR0000002", "SRR0000004"]}]
    cfg = config_from_dict(raw)
    store = StateStore(cfg.state_dir)

    def state(job, status, failed=None, hours=2.0, bins=3):
        def f(st):
            st["status"] = status
            for s in STAGES:
                st["stages"][s]["status"] = "done" if status == "done" else "pending"
            if failed:
                i = STAGES.index(failed)
                for s in STAGES[:i]:
                    st["stages"][s]["status"] = "done"
                st["stages"][failed]["status"] = "failed"
                st["error"] = "algae_markers exited with code 1: blastn not found"
            if status in ("done", "failed"):
                st["stages"]["assemble"].update(seconds=hours * 3600, facts={"peak_ram_gb": 41.5})
                st["stages"]["bin"]["facts"] = {"bins": bins, "peak_ram_gb": 12.0}
        store.update(job, f)

    # 1: positive control, Ostreococcus recovered as a known species; a host bin; a plastid circle
    write_job(cfg.results_dir / "SRR0000001",
              [qc("bin.1", "HQ", 96.1, 1.2, lineage="Chlorophyta"),
               qc("bin.2", "rejected", 40.0, 2.0, alga="not_algal", host_veto="coral host",
                  reasons="host veto: Metazoa")],
              [{"bin": "bin.1", "n_18S": 1, "n_16S_plastid": 1, "nuclear_lineage": OST,
                "nuclear_novelty": "known_species", "nuclear_best_identity": 100.0, "plastid_lineage": OST,
                "plastid_novelty": "known_species", "plastid_best_identity": 100.0,
                "photosynthetic_evidence": True},
               {"bin": "ns1circ0001", "n_16S_plastid": 1, "plastid_lineage": OST,
                "plastid_novelty": "known_species", "plastid_best_identity": 99.8,
                "photosynthetic_evidence": True, "flags": "no_markers_found"}],
              [placement("bin.1:18S_x:1", "18S", 100.0, OST, "known_species", support=0.99),
               placement("bin.1:plas_x:1", "16S_plastid", 100.0, OST, "known_species"),
               placement("ns1circ0001:plas_x:1", "16S_plastid", 99.8, OST, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S"), locus("bin.1:plas_x:1", "bin.1", "16S_plastid"),
               locus("ns1circ0001:plas_x:1", "ns1circ0001", "16S_plastid")])
    state("SRR0000001", "done")

    # 2: a red alga at 95.5% 18S to Galdieria (provisional: new genus), rbcL 97% (new species):
    #    the conservative call is new_species_candidate. An MQ bin with a disagreement flag.
    write_job(cfg.results_dir / "SRR0000002",
              [qc("bin.1", "HQ", 92.0, 0.8), qc("bin.3", "MQ", 61.0, 4.0), qc("bin.4", "LQ", 20.0, 1.0)],
              [{"bin": "bin.1", "n_18S": 1, "n_rbcL": 1, "nuclear_lineage": CYAN,
                "nuclear_novelty": "new_genus_candidate", "nuclear_best_identity": 95.5,
                "plastid_lineage": CYAN, "plastid_novelty": "new_species_candidate",
                "plastid_best_identity": 97.0, "photosynthetic_evidence": True},
               {"bin": "bin.3", "n_18S": 1, "n_rbcL": 1, "nuclear_lineage": MANT,
                "nuclear_novelty": "new_genus_candidate", "nuclear_best_identity": 96.0,
                "plastid_lineage": CYAN, "plastid_novelty": "new_family_candidate",
                "plastid_best_identity": 89.0, "photosynthetic_evidence": True,
                "flags": "nuclear_plastid_disagree,18S_weak_tree_support"}],
              [placement("bin.1:18S_x:1", "18S", 95.5, CYAN, "new_genus_candidate", support=0.93),
               placement("bin.1:rbcL_x:1", "rbcL", 97.0, CYAN, "new_species_candidate"),
               placement("bin.3:18S_x:1", "18S", 96.0, MANT, "new_genus_candidate", support=0.4,
                         flags="weak_tree_support"),
               placement("bin.3:rbcL_x:1", "rbcL", 89.0, CYAN, "new_family_candidate")],
              [locus("bin.1:18S_x:1", "bin.1", "18S"), locus("bin.1:rbcL_x:1", "bin.1", "rbcL"),
               locus("bin.3:18S_x:1", "bin.3", "18S"), locus("bin.3:rbcL_x:1", "bin.3", "rbcL")])
    state("SRR0000002", "done", hours=3.0)

    # 3: a coral sample: the 18S says animal
    write_job(cfg.results_dir / "SRR0000003",
              [qc("bin.1", "MQ", 70.0, 3.0, alga="algal_lineage_no_plastid")],
              [{"bin": "bin.1", "n_18S": 1, "nuclear_lineage": CORAL, "nuclear_novelty": "new_species_candidate",
                "nuclear_best_identity": 98.0, "flags": "host_animal,no_plastid_marker"}],
              [placement("bin.1:18S_x:1", "18S", 98.0, CORAL, "new_species_candidate")],
              [locus("bin.1:18S_x:1", "bin.1", "18S")])
    state("SRR0000003", "done")

    # 4: failed at placement, so only the QC result exists, in scratch
    write_tsv(cfg.work / "SRR0000004" / "qc" / "euk_qc" / "summary.tsv", QC_COLS,
              [qc("bin.1", "MQ", 55.0, 2.0, lineage="Bacillariophyceae")])
    state("SRR0000004", "failed", failed="place")
    # co_pond_set: not started
    return cfg, store


def make_report(cfg, store, **kw):
    out = results.write_report(cfg, build_jobs(cfg), store, **kw)
    return out, json.loads((out / "pilot_report.json").read_text(encoding="utf-8"))


def by(rows, **keys):
    hit = [r for r in rows if all(str(r[k]) == str(v) for k, v in keys.items())]
    assert len(hit) == 1, (keys, hit)
    return hit[0]


# --------------------------------------------------------------------------- tests


def test_per_bin_rows(tmp):
    cfg, store = setup(tmp)
    out, rep = make_report(cfg, store)
    bins = rep["bins"]
    b = by(bins, job="SRR0000001", bin="bin.1")
    assert (b["tier"], b["call"], b["kind"]) == ("HQ", "known_species", "nuclear_bin")
    assert b["nuclear_taxon"] == "Mamiellophyceae / Ostreococcus"
    assert b["matches_expected_genus"] == "yes" and b["novel_candidate"] == ""
    assert b["removed_pct"] == "10.0" and b["nuclear_mb"] == "25.00" and b["plastid_kb"] == "70.0"
    assert b["nuclear_tree_support"] == "0.99"
    assert by(bins, job="SRR0000001", bin="bin.2")["call"] == "rejected"
    circ = by(bins, job="SRR0000001", bin="ns1circ0001")
    assert circ["kind"] == "organelle_circle" and circ["call"] == "organelle:known_species"

    g = by(bins, job="SRR0000002", bin="bin.1")
    assert g["nuclear_novelty"] == "new_genus_candidate" and g["plastid_novelty"] == "new_species_candidate"
    assert g["novelty"] == "new_species_candidate" and g["novelty_basis"] == "18S+rbcL (conservative)"
    assert g["call"] == "new_species_candidate" and g["novel_candidate"] == "yes"
    assert g["plastid_marker"] == "rbcL" and g["class"] == "Bangiophyceae"
    assert g["matches_expected_genus"] == "yes"
    m = by(bins, job="SRR0000002", bin="bin.3")
    assert m["call"] == "new_genus_candidate" and "nuclear_plastid_disagree" in m["needs_review"]
    assert "18S_weak_tree_support" in m["needs_review"]
    assert by(bins, job="SRR0000002", bin="bin.4")["call"] == "unplaced"

    coral = by(bins, job="SRR0000003", bin="bin.1")
    assert coral["call"] == "host" and coral["novel_candidate"] == ""

    d = by(bins, job="SRR0000004", bin="bin.1")
    assert d["tier"] == "MQ" and d["call"] == "unplaced"

    with open(out / "pilot_bins.tsv", newline="", encoding="utf-8") as fh:
        tsv = list(csv.DictReader(fh, delimiter="\t"))
    assert len(tsv) == len(bins) == 8
    assert list(tsv[0]) == results.BIN_COLUMNS


def test_per_sample_rows(tmp):
    cfg, store = setup(tmp)
    out, rep = make_report(cfg, store)
    s = {r["job"]: r for r in rep["samples"]}
    assert list(s) == ["SRR0000001", "SRR0000002", "SRR0000003", "SRR0000004", "co_pond_set"]
    one = s["SRR0000001"]
    assert (one["HQ"], one["rejected"], one["organelle_circles"], one["algal_bins"]) == (1, 1, 1, 1)
    assert one["best_bin"] == "bin.1" and one["expected_genus_found"] == "yes"
    assert one["total_h"] == "2.00" and one["peak_ram_gb"] == 41.5 and one["outputs"] == "results"
    two = s["SRR0000002"]
    assert (two["HQ"], two["MQ"], two["LQ"], two["novel_candidates"]) == (1, 1, 1, 2)
    assert two["best_tier"] == "HQ" and two["best_call"] == "new_species_candidate"
    assert s["SRR0000003"]["expected_genus_found"] == "yes"   # found, but as a host
    four = s["SRR0000004"]
    assert (four["status"], four["failed_step"], four["outputs"], four["MQ"]) == ("failed", "place", "scratch", 1)
    assert four["expected_genus_found"] == "no"
    co = s["co_pond_set"]
    assert co["status"] == "pending" and co["checked"] == 0 and co["outputs"] == ""
    with open(out / "pilot_samples.tsv", newline="", encoding="utf-8") as fh:
        assert len(list(csv.DictReader(fh, delimiter="\t"))) == 5


def test_rollup(tmp):
    cfg, store = setup(tmp)
    out, rep = make_report(cfg, store)
    r = rep["rollup"]
    assert r["status"] == {"done": 3, "failed": 1, "pending": 1}
    assert r["failed_steps"] == {"place": 1}
    assert r["tiers"] == {"HQ": 2, "MQ": 3, "LQ": 1, "unscored": 0, "rejected": 1}
    calls = {c["call"]: c for c in r["calls"]}
    assert calls["known_species"]["HQ"] == 1
    assert calls["new_species_candidate"]["HQ"] == 1 and calls["new_genus_candidate"]["MQ"] == 1
    assert calls["host"]["MQ"] == 1 and calls["unplaced"]["MQ"] == 1
    assert [n["bin"] for n in r["novel"]] == ["bin.3", "bin.1"]   # deepest novelty first
    ctl = r["controls"]
    assert [c["job"] for c in ctl] == ["SRR0000001"] and ctl[0]["expected_genus_found"] == "yes"
    sl = {x["slice"]: x for x in r["by_slice"]}
    assert sl["A_coverage_ready"]["algal genomes"] == 2 and sl["A_coverage_ready"]["per done job"] == "1.00"
    assert r["hours_total"] == 9.0 and r["peak_ram_gb"] == 41.5
    md = (out / "pilot_report.md").read_text(encoding="utf-8")
    html = (out / "pilot_report.html").read_text(encoding="utf-8")
    for text in (md, html):
        assert "5 jobs: 3 done, 1 failed, 1 pending." in text
        assert "2 HQ+MQ bins are novelty candidates" in text
        assert "Positive controls" in text and "SRR0000001" in text
        assert "algae_markers defaults" in text
    assert html.startswith("<!DOCTYPE html>") and "<script" not in html


def test_calibrated_thresholds_change_calls(tmp):
    """A thresholds file re-derives calls from identity without re-running placement."""
    th = tmp / "thresholds.json"
    th.write_text(json.dumps({"18S": {"species": 99.0, "genus": 95.0, "family": 93.0, "order": 90.0,
                                      "class": 85.0}}))
    cfg, store = setup(tmp, novelty_thresholds=str(th))
    _, rep = make_report(cfg, store)
    g = by(rep["bins"], job="SRR0000002", bin="bin.1")
    assert g["nuclear_novelty"] == "new_species_candidate"          # 95.5 now passes the genus line
    assert g["nuclear_novelty_recorded"] == "new_genus_candidate"
    assert g["novelty_source"] == "default"
    # markers the file leaves out keep the package defaults
    assert g["plastid_novelty"] == "new_species_candidate"
    assert rep["rollup"]["thresholds_source"] == str(th)
    # --thresholds on the command line wins over the config
    th2 = tmp / "strict.json"
    th2.write_text(json.dumps({"18S": {"species": 99.9, "genus": 99.5, "family": 99.0, "order": 98.0,
                                       "class": 97.0}}))
    _, rep = make_report(cfg, store, thresholds=th2)
    assert by(rep["bins"], job="SRR0000002", bin="bin.1")["nuclear_novelty"] == "new_class_or_deeper"


def fake_taxonomy_with_groups():
    """algae_markers.taxonomy as on the calibration branch: by_group per algal lineage."""
    sys.path.insert(0, str(MARKERS_SRC))
    try:
        import algae_markers.taxonomy as real
    finally:
        sys.path.remove(str(MARKERS_SRC))
    if hasattr(real, "thresholds_from_dict") and hasattr(real, "algal_group"):
        return real
    t = types.SimpleNamespace(**{k: getattr(real, k) for k in dir(real) if not k.startswith("__")})

    def thresholds_from_dict(d):
        return real.Thresholds.from_dict(d), {g: real.Thresholds.from_dict(v)
                                             for g, v in (d.get("by_group") or {}).items()}

    def algal_group(lineage):
        names = set(lineage)
        return "red_algae" if "Rhodophyta" in names else ("green_algae" if "Chlorophyta" in names else None)
    t.thresholds_from_dict, t.algal_group, t.DEFAULT_GROUP_THRESHOLDS = thresholds_from_dict, algal_group, {}
    return t


def test_group_thresholds(tmp):
    th = tmp / "thresholds.json"
    pooled = {"species": 99.0, "genus": 97.0, "family": 95.0, "order": 92.0, "class": 88.0}
    th.write_text(json.dumps({"18S": {**pooled, "by_group": {
        "red_algae": {"species": 98.0, "genus": 95.0, "family": 93.0, "order": 90.0, "class": 85.0}}}}))
    rules = results.NoveltyRules.load(th, fake_taxonomy_with_groups())
    assert rules.call("18S", 95.5, CYAN, "x") == ("new_species_candidate", "red_algae")
    assert rules.call("18S", 95.5, OST, "x") == ("new_genus_candidate", "default")
    assert rules.call("18S", None, OST, "no_reference_hit") == ("no_reference_hit", "recorded")
    sets = [(r["marker"], r["set"]) for r in rules.table()]
    assert ("18S", "red_algae") in sets and ("18S", "default") in sets


def test_bad_thresholds_file(tmp):
    tax = fake_taxonomy_with_groups()
    for text in ("not json", "[1, 2]", json.dumps({"28S": {}}), json.dumps({"18S": {"species": 99}})):
        p = tmp / "bad.json"
        p.write_text(text)
        with pytest.raises(ConfigError):
            results.NoveltyRules.load(p, tax)
    with pytest.raises(ConfigError):
        results.NoveltyRules.load(tmp / "missing.json", tax)
    with pytest.raises(ConfigError):
        results.NoveltyRules.load(tmp / "x.json", None)   # a file but no algae_markers to read it


def test_without_algae_markers_keeps_recorded_calls(tmp, monkeypatch):
    cfg, store = setup(tmp)
    monkeypatch.setattr(results, "_markers_taxonomy", lambda cfg=None: None)
    _, rep = make_report(cfg, store)
    g = by(rep["bins"], job="SRR0000002", bin="bin.1")
    assert g["nuclear_novelty"] == "new_genus_candidate" and g["novelty_source"] == "recorded"
    assert rep["rollup"]["thresholds_source"] == ""
    assert rep["rollup"]["thresholds"][0]["set"].startswith("provisional")


def test_markers_src_import_leaves_no_fake_behind(tmp):
    raw = base_config(tmp)   # markers_src points at the stand-in packages, which have no taxonomy
    cfg = config_from_dict(raw)
    assert results._markers_taxonomy(cfg) is None
    assert "algae_markers" not in sys.modules
    assert str(cfg.path("markers_src")) not in sys.path


def test_count_tiers_setting(tmp):
    cfg, store = setup(tmp, count_tiers=["HQ"])
    _, rep = make_report(cfg, store)
    assert [n["bin"] for n in rep["rollup"]["novel"]] == ["bin.1"]
    cfg.raw["report"]["count_tiers"] = ["XQ"]
    with pytest.raises(ConfigError):
        make_report(cfg, store)


def test_empty_pilot(tmp):
    raw = base_config(tmp)
    cfg = config_from_dict(raw)
    out, rep = make_report(cfg, StateStore(cfg.state_dir))
    assert rep["rollup"]["status"] == {"pending": 4}
    assert "None yet." in (out / "pilot_report.md").read_text(encoding="utf-8")


def test_report_refreshes_with_summary_and_never_breaks_it(tmp, monkeypatch):
    cfg, store = setup(tmp, after_each_job=True)
    write_summary(cfg, build_jobs(cfg), store)
    assert (cfg.data / "report" / "pilot_report.html").is_file()

    def boom(*a, **k):
        raise RuntimeError("bad input")
    monkeypatch.setattr(results, "write_report", boom)
    (cfg.data / "pilot_summary.tsv").unlink()
    write_summary(cfg, build_jobs(cfg), store)          # logs a warning, no exception
    assert (cfg.data / "pilot_summary.tsv").is_file()


def test_cli_report(tmp):
    from conftest import write_toml
    cfg, store = setup(tmp)
    toml = tmp / "pilot.toml"
    write_toml(toml, cfg.raw)
    out = tmp / "my report"
    r = subprocess.run([sys.executable, "-m", "pilot_runner", "report", "--config", str(toml), "--out", str(out),
                        "--slice", "A"], env=dict(os.environ, PYTHONPATH=SRC),
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rep = json.loads((out / "pilot_report.json").read_text(encoding="utf-8"))
    assert [s["job"] for s in rep["samples"]] == ["SRR0000002", "SRR0000003"]
    bad = tmp / "bad.json"
    bad.write_text("{}")
    r = subprocess.run([sys.executable, "-m", "pilot_runner", "report", "--config", str(toml),
                        "--thresholds", str(bad)], env=dict(os.environ, PYTHONPATH=SRC),
                       capture_output=True, text=True)
    assert r.returncode == 2 and "novelty thresholds" in r.stderr
