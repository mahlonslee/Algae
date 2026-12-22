"""Pass/fail for the positive controls (slice E), on synthetic euk_qc and algae_markers
output written with those packages' own writers (helpers from test_results)."""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import base_config, write_toml
from test_results import MARKERS_SRC, SRC, locus, placement, qc, write_job, write_organelles, write_refs
from pilot_runner import controls, results
from pilot_runner.config import ConfigError, config_from_dict
from pilot_runner.jobs import build_jobs
from pilot_runner.state import STAGES, StateStore

PHAEO = ("Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae;Bacillariophyceae_X;Phaeodactylaceae;"
         "Phaeodactylum;Phaeodactylum_tricornutum")
NANNO_FAMILY = "Eukaryota;TSAR;Stramenopiles;Gyrista;Eustigmatophyceae;Eustigmatophyceae_X;Eustigmatophyceae_XX"
NANNO = NANNO_FAMILY + ";Nannochloropsis;Nannochloropsis_oceanica"
MICRO = NANNO_FAMILY + ";Microchloropsis;Microchloropsis_gaditana"
CHLAMY = ("Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Chlorophyceae;Chlamydomonadales;"
          "Chlamydomonadaceae;Chlamydomonas;Chlamydomonas_reinhardtii")
VOLVOX = ("Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Chlorophyceae;Chlamydomonadales;"
          "Volvocaceae;Volvox;Volvox_carteri")

CONTROLS = [  # rank, acc, genus, layout
    (108, "SRR37784535", "Phaeodactylum", "PAIRED"),
    (109, "ERR13834996", "Nannochloropsis", "PAIRED"),
    (110, "SRR7526649", "Chlamydomonas", "PAIRED"),
    (111, "ERR10493237", "Chlorella", "SINGLE"),
]


def make_cfg(tmp: Path, **report):
    raw = base_config(tmp)
    sl = tmp / "shortlist.csv"
    with open(sl, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "acc", "slice", "gbp_total", "librarylayout", "dominant_genus", "habitat"])
        w.writerow([1, "SRR0000009", "A_coverage_ready", 5.0, "PAIRED", "Ostreococcus", "marine"])
        for rank, acc, genus, layout in CONTROLS:
            w.writerow([rank, acc, "E_positive_control", 14.0, layout, genus, "other"])
    raw["paths"]["shortlist"] = str(sl)
    raw["paths"]["markers_src"] = str(MARKERS_SRC)
    raw["run"]["max_ram_gb"] = 46
    raw["report"] = {"after_each_job": False, **report}
    cfg = config_from_dict(raw)
    write_refs(Path(cfg.raw["place"]["refs"]))
    return cfg, StateStore(cfg.state_dir)


def set_state(store, job, status, failed=None, ram=41.5):
    def f(st):
        st["status"] = status
        for s in STAGES:
            st["stages"][s]["status"] = "done" if status == "done" else "pending"
        if failed:
            i = STAGES.index(failed)
            for s in STAGES[:i]:
                st["stages"][s]["status"] = "done"
            st["stages"][failed]["status"] = "failed"
            st["error"] = "bm-graph exited with code 3"
        if status in ("done", "failed"):
            st["stages"]["assemble"].update(seconds=3 * 3600, facts={"peak_ram_gb": ram})
            st["stages"]["bin"]["facts"] = {"bins": 4, "peak_ram_gb": 12.0}
    store.update(job, f)


def good_phaeo(cfg, store, ident18=100.0, ram=41.5):
    write_job(cfg.results_dir / "SRR37784535",
              [qc("bin.1", "HQ", 93.4, 1.5, lineage="Bacillariophyceae", nuclear_bp=26_800_000,
                  plastid_bp=117_300, mitochondrion_bp=77_100),
               qc("bin.2", "rejected", 30.0, 1.0, alga="not_algal")],
              [{"bin": "bin.1", "n_18S": 1, "n_16S_plastid": 1, "nuclear_lineage": PHAEO,
                "nuclear_novelty": "known_species", "nuclear_best_identity": ident18, "plastid_lineage": PHAEO,
                "plastid_novelty": "known_species", "plastid_best_identity": 100.0,
                "photosynthetic_evidence": True}],
              [placement("bin.1:18S_x:1", "18S", ident18, PHAEO, "known_species", support=0.99),
               placement("bin.1:plas_x:1", "16S_plastid", 100.0, PHAEO, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S"), locus("bin.1:plas_x:1", "bin.1", "16S_plastid")])
    set_state(store, "SRR37784535", "done", ram=ram)


def full_batch(cfg, store):
    good_phaeo(cfg, store)
    # Nannochloropsis: MQ at 86%, 18S stops at family level, plastid 16S names N. oceanica,
    # plastid as its own closed circle, no mitochondrion in the bin
    write_job(cfg.results_dir / "ERR13834996",
              [qc("bin.1", "MQ", 86.0, 2.0, lineage="Eustigmatophyceae", nuclear_bp=29_500_000,
                  plastid_bp=0, mitochondrion_bp=0)],
              [{"bin": "bin.1", "n_18S": 1, "n_16S_plastid": 1, "nuclear_lineage": NANNO_FAMILY,
                "nuclear_novelty": "known_species", "nuclear_best_identity": 100.0, "plastid_lineage": NANNO,
                "plastid_novelty": "known_species", "plastid_best_identity": 99.9,
                "photosynthetic_evidence": True},
               {"bin": "ns1circ0001", "n_16S_plastid": 1, "plastid_lineage": NANNO,
                "plastid_novelty": "known_species", "plastid_best_identity": 99.9,
                "photosynthetic_evidence": True}],
              [placement("bin.1:18S_x:1", "18S", 100.0, NANNO_FAMILY, "known_species"),
               placement("bin.1:plas_x:1", "16S_plastid", 99.9, NANNO, "known_species"),
               placement("ns1circ0001:plas_x:1", "16S_plastid", 99.9, NANNO, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S"), locus("bin.1:plas_x:1", "bin.1", "16S_plastid"),
               locus("ns1circ0001:plas_x:1", "ns1circ0001", "16S_plastid")])
    set_state(store, "ERR13834996", "done")
    # Chlamydomonas split under a 45 Mb cap: the best piece is LQ, 46 Mb
    write_job(cfg.results_dir / "SRR7526649",
              [qc("bin.1", "LQ", 45.9, 0.5, lineage="Chlorophyceae", nuclear_bp=46_000_000,
                  plastid_bp=204_000, mitochondrion_bp=15_800)],
              [{"bin": "bin.1", "n_18S": 1, "n_16S_plastid": 1, "nuclear_lineage": CHLAMY,
                "nuclear_novelty": "known_species", "nuclear_best_identity": 100.0, "plastid_lineage": CHLAMY,
                "plastid_novelty": "known_species", "plastid_best_identity": 100.0,
                "photosynthetic_evidence": True}],
              [placement("bin.1:18S_x:1", "18S", 100.0, CHLAMY, "known_species"),
               placement("bin.1:plas_x:1", "16S_plastid", 100.0, CHLAMY, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S"), locus("bin.1:plas_x:1", "bin.1", "16S_plastid")])
    set_state(store, "SRR7526649", "done")
    set_state(store, "ERR10493237", "skipped")


def run(cfg, store):
    out = results.write_report(cfg, build_jobs(cfg), store)
    rep = json.loads((out / "pilot_report.json").read_text(encoding="utf-8"))
    cc = rep["rollup"]["control_check"]
    return out, cc, {c["job"]: c for c in cc["controls"]}


def checks(cc, job):
    return {c["check"]: c for c in cc["checks"] if c["job"] == job}


def test_organelles_paired_by_the_organelle_track_count(tmp):
    # Nannochloropsis with neither organelle in the bin: the organelle track paired a
    # 116.8 kb plastid circle and a linear 39.5 kb mitochondrion bin with bin.1
    cfg, store = make_cfg(tmp)
    root = cfg.results_dir / "ERR13834996"
    write_job(root,
              [qc("bin.1", "HQ", 93.0, 2.0, lineage="Eustigmatophyceae", nuclear_bp=29_500_000,
                  plastid_bp=0, mitochondrion_bp=0)],
              [{"bin": "bin.1", "n_18S": 1, "nuclear_lineage": NANNO_FAMILY,
                "nuclear_novelty": "known_species", "nuclear_best_identity": 100.0},
               {"bin": "ns1circ0001", "n_16S_plastid": 1, "plastid_lineage": NANNO,
                "plastid_novelty": "known_species", "plastid_best_identity": 99.9,
                "photosynthetic_evidence": True}],
              [placement("bin.1:18S_x:1", "18S", 100.0, NANNO_FAMILY, "known_species"),
               placement("ns1circ0001:plas_x:1", "16S_plastid", 99.9, NANNO, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S"),
               locus("ns1circ0001:plas_x:1", "ns1circ0001", "16S_plastid")])
    write_organelles(root,
                     [{"file": "ns1circ0001", "kind": "circle", "category": "plastid", "bp": 116_800,
                       "plastid_bp": 116_800, "circular": True, "paired_bin": "bin.1",
                       "pair_basis": "lineage agrees to class"},
                      {"file": "bin.44", "kind": "fragment", "category": "mitochondrion", "bp": 39_500,
                       "mitochondrion_bp": 39_500, "circular": False, "paired_bin": "bin.1",
                       "pair_basis": "lineage agrees to class"},
                      {"file": "bin.45", "kind": "fragment", "category": "prokaryote", "bp": 900_000}],
                     [{"bin": "bin.1", "tier": "HQ", "paired_plastid_bp": 116_800,
                       "paired_plastid_files": "ns1circ0001", "paired_mitochondrion_bp": 39_500,
                       "paired_mitochondrion_files": "bin.44"}])
    set_state(store, "ERR13834996", "done")
    out, cc, by = run(cfg, store)
    n = checks(cc, "ERR13834996")
    assert n["plastid recovered"]["result"] == "PASS" and "116.8 kb paired" in n["plastid recovered"]["observed"]
    assert n["mitochondrion recovered"]["result"] == "PASS"
    assert "39.5 kb paired" in n["mitochondrion recovered"]["observed"]

    def read(name):
        with open(out / name, newline="", encoding="utf-8-sig") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    rows = read("pilot_bins.tsv")
    by_bin = {r["bin"]: r for r in rows if r["job"] == "ERR13834996"}
    assert by_bin["bin.1"]["paired_plastid_kb"] == "116.8" and by_bin["bin.1"]["paired_mito_kb"] == "39.5"
    assert by_bin["bin.1"]["paired_organelles"] == "ns1circ0001,bin.44"
    assert by_bin["ns1circ0001"]["kind"] == "organelle_circle" and by_bin["ns1circ0001"]["organelle_kb"] == "116.8"
    assert by_bin["ns1circ0001"]["paired_bin"] == "bin.1"
    assert by_bin["bin.44"]["kind"] == "organelle_fragment" and by_bin["bin.44"]["organelle_type"] == "mitochondrion"
    assert "bin.45" not in by_bin                    # a bacterial small bin is not listed
    sample = next(r for r in read("pilot_samples.tsv") if r["job"] == "ERR13834996")
    assert sample["organelles_paired"] == "2"


def test_unpaired_circle_length_is_now_checked(tmp):
    cfg, store = make_cfg(tmp)
    full_batch(cfg, store)
    write_organelles(cfg.results_dir / "ERR13834996",
                     [{"file": "ns1circ0001", "kind": "circle", "category": "plastid", "bp": 60_000,
                       "plastid_bp": 60_000, "circular": True,
                       "pair_basis": "ambiguous: 2 bins agree to class"}])
    out, cc, by = run(cfg, store)
    n = checks(cc, "ERR13834996")
    assert n["plastid recovered"]["result"] == "WARN" and "60 kb" in n["plastid recovered"]["observed"]


def test_full_batch(tmp):
    cfg, store = make_cfg(tmp)
    full_batch(cfg, store)
    out, cc, by = run(cfg, store)
    assert list(by) == ["SRR37784535", "ERR13834996", "SRR7526649", "ERR10493237"]   # slice E only
    assert by["SRR37784535"]["verdict"] == "PASS", checks(cc, "SRR37784535")
    assert by["SRR37784535"]["bin"] == "bin.1" and by["SRR37784535"]["fails"] == 0

    n = checks(cc, "ERR13834996")
    assert by["ERR13834996"]["verdict"] == "WARN"
    assert n["18S names the genus"]["result"] == "PASS"          # family-level name is fine for this genus
    assert n["QC tier"]["result"] == "WARN" and n["completeness %"]["result"] == "WARN"
    assert n["plastid recovered"]["result"] == "PASS" and "ns1circ0001" in n["plastid recovered"]["observed"]
    assert n["mitochondrion recovered"]["result"] == "WARN"

    c = checks(cc, "SRR7526649")
    assert by["SRR7526649"]["verdict"] == "FAIL"
    assert c["QC tier"]["result"] == "FAIL" and c["completeness %"]["result"] == "FAIL"
    assert c["nuclear size Mb"]["result"] == "FAIL"              # 46 Mb against 95-125 (70-150)
    assert c["plastid recovered"]["result"] == "PASS"
    assert by["SRR7526649"]["first_problem"].startswith("QC tier")

    assert by["ERR10493237"]["verdict"] == "NOT_RUN"
    assert "single" in checks(cc, "ERR10493237")["job finished"]["detail"].lower()
    assert cc["verdict"] == "FAIL"

    tsv = (out / "controls_check.tsv").read_text(encoding="utf-8-sig").splitlines()
    assert tsv[0].split("\t") == controls.CHECK_COLUMNS and len(tsv) == len(cc["checks"]) + 1
    for name in ("pilot_report.md", "pilot_report.html"):
        text = (out / name).read_text(encoding="utf-8")
        assert "Positive controls: FAIL" in text and "every check" in text


def test_pass_with_unfinished_controls(tmp):
    cfg, store = make_cfg(tmp)
    good_phaeo(cfg, store)
    set_state(store, "ERR10493237", "skipped")
    _, cc, by = run(cfg, store)
    assert cc["verdict"] == "PASS" and "1 of 4 controls finished" in cc["line"]
    assert by["ERR13834996"]["verdict"] == "NOT_RUN"


def test_nothing_finished(tmp):
    cfg, store = make_cfg(tmp)
    _, cc, _ = run(cfg, store)
    assert cc["verdict"] == "NOT_RUN"


def test_failed_job_fails_its_control(tmp):
    cfg, store = make_cfg(tmp)
    good_phaeo(cfg, store)
    set_state(store, "SRR7526649", "failed", failed="assemble")
    _, cc, by = run(cfg, store)
    assert by["SRR7526649"]["verdict"] == "FAIL" and cc["verdict"] == "FAIL"
    assert "assemble" in checks(cc, "SRR7526649")["job finished"]["detail"]


def test_known_alga_called_novel_fails(tmp):
    # 18S at 96% under the provisional cut-offs in the reference sets: new genus candidate
    cfg, store = make_cfg(tmp)
    good_phaeo(cfg, store, ident18=96.0)
    _, cc, by = run(cfg, store)
    p = checks(cc, "SRR37784535")
    assert p["18S novelty call"]["observed"] == "new_genus_candidate" and p["18S novelty call"]["result"] == "FAIL"
    # the plastid still says known species, and the headline call is the more conservative of
    # the two, so the bin is not a novelty candidate; the 18S check fails it on its own
    assert p["not a novelty candidate"]["result"] == "PASS"
    assert by["SRR37784535"]["verdict"] == "FAIL"


def test_wrong_genus_and_ram(tmp):
    cfg, store = make_cfg(tmp)
    write_job(cfg.results_dir / "SRR7526649",
              [qc("bin.1", "HQ", 95.0, 1.0, lineage="Chlorophyceae", nuclear_bp=110_000_000)],
              [{"bin": "bin.1", "n_18S": 1, "nuclear_lineage": VOLVOX, "nuclear_novelty": "known_species",
                "nuclear_best_identity": 100.0}],
              [placement("bin.1:18S_x:1", "18S", 100.0, VOLVOX, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S")])
    set_state(store, "SRR7526649", "done", ram=52.0)
    _, cc, by = run(cfg, store)
    c = checks(cc, "SRR7526649")
    assert c["expected genus recovered"]["result"] == "FAIL" and "Volvox" in c["expected genus recovered"]["observed"]
    assert c["peak RAM"]["result"] == "WARN"
    assert by["SRR7526649"]["verdict"] == "FAIL"


def test_microchloropsis_counts_as_nannochloropsis(tmp):
    cfg, store = make_cfg(tmp)
    write_job(cfg.results_dir / "ERR13834996",
              [qc("bin.1", "HQ", 95.0, 1.0, nuclear_bp=29_000_000, plastid_bp=117_000, mitochondrion_bp=40_000)],
              [{"bin": "bin.1", "n_18S": 1, "n_16S_plastid": 1, "nuclear_lineage": MICRO,
                "nuclear_novelty": "known_species", "nuclear_best_identity": 100.0, "plastid_lineage": MICRO,
                "plastid_novelty": "known_species", "plastid_best_identity": 100.0}],
              [placement("bin.1:18S_x:1", "18S", 100.0, MICRO, "known_species"),
               placement("bin.1:plas_x:1", "16S_plastid", 100.0, MICRO, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S"), locus("bin.1:plas_x:1", "bin.1", "16S_plastid")])
    set_state(store, "ERR13834996", "done")
    out, cc, by = run(cfg, store)
    assert by["ERR13834996"]["verdict"] == "PASS", checks(cc, "ERR13834996")
    rep = json.loads((out / "pilot_report.json").read_text(encoding="utf-8"))
    s = next(s for s in rep["samples"] if s["job"] == "ERR13834996")
    assert s["expected_genus_found"] == "yes"
    b = next(b for b in rep["bins"] if b["job"] == "ERR13834996")
    assert b["mito_kb"] == "40.0" and b["matches_expected_genus"] == "yes"


def test_controls_file_overrides(tmp):
    over = tmp / "controls.json"
    over.write_text(json.dumps({"SRR37784535": {"completeness": {"pass": 95, "warn": 94}}}))
    cfg, store = make_cfg(tmp, controls_file=str(over))
    good_phaeo(cfg, store)
    _, cc, by = run(cfg, store)
    assert checks(cc, "SRR37784535")["completeness %"]["result"] == "FAIL"
    assert by["SRR37784535"]["organism"] == "Phaeodactylum tricornutum"   # rest kept


@pytest.mark.parametrize("text", ["not json", "[1, 2]", '{"SRR1": 3}'])
def test_bad_controls_file(tmp, text):
    bad = tmp / "controls.json"
    bad.write_text(text)
    with pytest.raises(ConfigError, match="controls_file"):
        controls.load_controls(bad)


def test_cli_controls_exit_codes(tmp):
    cfg, store = make_cfg(tmp)
    toml = tmp / "pilot.toml"
    write_toml(toml, cfg.raw)
    env = dict(os.environ, PYTHONPATH=SRC)

    def cli():
        return subprocess.run([sys.executable, "-m", "pilot_runner", "controls", "--config", str(toml)],
                              env=env, capture_output=True, text=True)
    r = cli()
    assert r.returncode == 3, r.stderr
    good_phaeo(cfg, store)
    r = cli()
    assert r.returncode == 0, r.stdout + r.stderr
    assert "PASS" in r.stdout and "SRR37784535" in r.stdout
    full_batch(cfg, store)
    r = cli()
    assert r.returncode == 1 and "FAIL" in r.stdout and "QC tier" in r.stdout
    # the whole report is refreshed, not only slice E
    rep = json.loads((cfg.data / "report" / "pilot_report.json").read_text(encoding="utf-8"))
    assert "SRR0000009" in [s["job"] for s in rep["samples"]]


def test_default_controls_match_the_shortlist():
    """Every slice E run of the real shortlist has expected values, with the same genus."""
    sl = Path(__file__).resolve().parents[2] / "research" / "pilot-shortlist" / "algae_pilot_shortlist.csv"
    with open(sl, newline="", encoding="utf-8-sig") as fh:
        rows = [r for r in csv.DictReader(fh) if r["slice"].startswith("E")]
    assert len(rows) == 4
    for r in rows:
        exp = controls.CONTROLS[r["acc"]]
        assert exp["genus"] == r["dominant_genus"]
        assert exp["class"] == r["dominant_class"]
        lo, hi = exp["nuclear_mb"]["pass"]
        assert lo <= float(r["assumed_genome_mb"]) <= hi


@pytest.mark.parametrize("needs_genome,result", [(False, "FAIL"), (True, "WARN")])
def test_known_alga_as_novelty_candidate_fails(tmp, needs_genome, result):
    # 18S only, at 96%: the bin itself becomes a novelty candidate. With no genome check on file,
    # [report] novelty_needs_genome holds the claim back, and the check warns instead of failing.
    cfg, store = make_cfg(tmp, novelty_needs_genome=needs_genome)
    write_job(cfg.results_dir / "SRR37784535",
              [qc("bin.1", "HQ", 93.4, 1.5, nuclear_bp=26_800_000)],
              [{"bin": "bin.1", "n_18S": 1, "nuclear_lineage": PHAEO, "nuclear_novelty": "new_genus_candidate",
                "nuclear_best_identity": 96.0}],
              [placement("bin.1:18S_x:1", "18S", 96.0, PHAEO, "new_genus_candidate")],
              [locus("bin.1:18S_x:1", "bin.1", "18S")])
    set_state(store, "SRR37784535", "done")
    _, cc, by = run(cfg, store)
    p = checks(cc, "SRR37784535")
    assert p["not a novelty candidate"]["result"] == result
    assert p["plastid marker names the genus"]["result"] == "WARN"
    assert by["SRR37784535"]["verdict"] == "FAIL"     # the 18S novelty check still fails the control


def test_class_level_18s_still_finds_the_bin(tmp):
    # a Phaeodactylum bin whose 18S stops at the class and whose plastid names nothing:
    # the bin is still found, and the 18S check only warns
    cls_only = "Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae"
    cfg, store = make_cfg(tmp)
    write_job(cfg.results_dir / "SRR37784535",
              [qc("bin.1", "HQ", 93.0, 1.0, nuclear_bp=27_000_000, plastid_bp=117_000, mitochondrion_bp=77_000)],
              [{"bin": "bin.1", "n_18S": 1, "nuclear_lineage": cls_only, "nuclear_novelty": "known_species",
                "nuclear_best_identity": 99.9}],
              [placement("bin.1:18S_x:1", "18S", 99.9, cls_only, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S")])
    set_state(store, "SRR37784535", "done")
    _, cc, by = run(cfg, store)
    p = checks(cc, "SRR37784535")
    assert p["expected genus recovered"]["result"] == "PASS"
    assert p["18S names the genus"]["result"] == "WARN"
    assert by["SRR37784535"]["verdict"] == "WARN"


def test_partial_nested_override_and_bad_ranges(tmp):
    over = tmp / "c.json"
    over.write_text(json.dumps({"SRR37784535": {"completeness": {"pass": 95}}}))
    c = controls.load_controls(over)["SRR37784535"]["completeness"]
    assert c == {"pass": 95, "warn": 60}
    over.write_text(json.dumps({"SRR9": {"genus": "X", "nuclear_mb": {"pass": 5, "warn": [1, 9]}}}))
    with pytest.raises(ConfigError, match="nuclear_mb"):
        controls.load_controls(over)


def test_genus_named_bin_beats_a_better_class_only_bin(tmp):
    # another diatom with a better tier sits next to the real, named Phaeodactylum bin
    cls_only = "Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae"
    cfg, store = make_cfg(tmp)
    write_job(cfg.results_dir / "SRR37784535",
              [qc("bin.1", "HQ", 95.0, 1.0, nuclear_bp=27_000_000),
               qc("bin.2", "MQ", 80.0, 1.0, nuclear_bp=12_000_000)],
              [{"bin": "bin.1", "n_18S": 1, "nuclear_lineage": cls_only, "nuclear_novelty": "known_species",
                "nuclear_best_identity": 99.9},
               {"bin": "bin.2", "n_18S": 1, "nuclear_lineage": PHAEO, "nuclear_novelty": "known_species",
                "nuclear_best_identity": 100.0}],
              [placement("bin.1:18S_x:1", "18S", 99.9, cls_only, "known_species"),
               placement("bin.2:18S_x:1", "18S", 100.0, PHAEO, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S"), locus("bin.2:18S_x:1", "bin.2", "18S")])
    set_state(store, "SRR37784535", "done")
    _, cc, by = run(cfg, store)
    assert by["SRR37784535"]["bin"] == "bin.2"
    p = checks(cc, "SRR37784535")
    assert p["nuclear size Mb"]["result"] == "FAIL" and by["SRR37784535"]["verdict"] == "FAIL"


def test_override_values_must_be_numbers(tmp):
    over = tmp / "c.json"
    over.write_text(json.dumps({"SRR37784535": {"completeness": {"pass": "90"}}}))
    with pytest.raises(ConfigError, match="completeness"):
        controls.load_controls(over)


def test_in_bin_plastid_plus_paired_duplicate_still_passes(tmp):
    cfg, store = make_cfg(tmp)
    good_phaeo(cfg, store)                       # 117.3 kb plastid already in the bin
    write_organelles(cfg.results_dir / "SRR37784535",
                     [{"file": "ns1circ0001", "kind": "circle", "category": "plastid", "bp": 117_400,
                       "plastid_bp": 117_400, "circular": True, "paired_bin": "bin.1"}],
                     [{"bin": "bin.1", "paired_plastid_bp": 117_400, "paired_plastid_files": "ns1circ0001"}])
    out, cc, by = run(cfg, store)
    p = checks(cc, "SRR37784535")["plastid recovered"]
    assert p["result"] == "PASS" and "two copies" in p["detail"]


def test_organelles_only_job_is_reported(tmp):
    cfg, store = make_cfg(tmp)
    write_organelles(cfg.results_dir / "SRR0000009",
                     [{"file": "ns1circ0001", "kind": "circle", "category": "plastid", "bp": 80_000,
                       "plastid_bp": 80_000, "circular": True, "pair_basis": "no nuclear bin in the sample"}])
    set_state(store, "SRR0000009", "done")
    out, cc, by = run(cfg, store)
    with open(out / "pilot_bins.tsv", newline="", encoding="utf-8-sig") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["job"] == "SRR0000009"]
    assert [r["bin"] for r in rows] == ["ns1circ0001"] and rows[0]["organelle_kb"] == "80.0"


# --------------------------------------------------------------------------- review fixes

NO_RRNA = "HQ markers, but no nuclear 18S/28S found in the bin or linked to it"   # default "any" rule
NO_RRNA_ALL = "HQ markers, but nuclear rRNA missing: 18S, 28S, 5.8S"  # "all" rule, none found
NO_RRNA_18S = "HQ markers, but nuclear rRNA missing: 18S"            # "all" rule, 28S and 5.8S found
OLD_NO_RRNA = "HQ markers, but no nuclear 18S/28S found"            # tables from before 18 Dec 2026


def _phaeo_mq_no_rrna(cfg, store, n18s=1, reasons=NO_RRNA, nuclear=("c1", "c2"), partial=False, rule="any"):
    """The Phaeodactylum control as euk_qc grades it for want of nuclear rRNA: HQ markers, MQ tier.
    The 18S locus is on contig c1; `nuclear` are the contigs euk_qc kept (<bin>.nuclear.fa),
    None for no such file."""
    qc_dir = cfg.results_dir / "SRR37784535" / "qc" / "euk_qc"
    if nuclear is not None:
        qc_dir.mkdir(parents=True, exist_ok=True)
        (qc_dir / "bin.1.nuclear.fa").write_text("".join(f">{c} len=4\nACGT\n" for c in nuclear),
                                                encoding="utf-8")
    loc18 = dict(locus("bin.1:18S_x:1", "bin.1", "18S"), partial=partial, touches_contig_end=partial)
    write_job(cfg.results_dir / "SRR37784535",
              [qc("bin.1", "MQ", 93.4, 1.5, lineage="Bacillariophyceae", nuclear_bp=26_800_000,
                  plastid_bp=117_300, mitochondrion_bp=77_100, reasons=reasons,
                  **({"hq_rrna_rule": rule} if rule else {}))],
              [{"bin": "bin.1", "n_18S": n18s, "n_16S_plastid": 1, "nuclear_lineage": PHAEO if n18s else "",
                "nuclear_novelty": "known_species" if n18s else "", "nuclear_best_identity": 100.0 if n18s else None,
                "plastid_lineage": PHAEO, "plastid_novelty": "known_species", "plastid_best_identity": 100.0,
                "photosynthetic_evidence": True}],
              ([placement("bin.1:18S_x:1", "18S", 100.0, PHAEO, "known_species", support=0.99)] if n18s else [])
              + [placement("bin.1:plas_x:1", "16S_plastid", 100.0, PHAEO, "known_species")],
              ([loc18] if n18s else [])
              + [locus("bin.1:plas_x:1", "bin.1", "16S_plastid")])
    set_state(store, "SRR37784535", "done")


def test_mq_only_for_missing_rrna_is_hq_when_placement_found_18s(tmp):
    # euk_qc found no nuclear rRNA, placement found the 18S: the bin is HQ everywhere
    cfg, store = make_cfg(tmp)
    _phaeo_mq_no_rrna(cfg, store)
    out, cc, by = run(cfg, store)
    rep = json.loads((out / "pilot_report.json").read_text(encoding="utf-8"))
    b = next(r for r in rep["bins"] if r["job"] == "SRR37784535" and r["bin"] == "bin.1")
    assert b["tier"] == "HQ"
    assert b["reasons"] == NO_RRNA + " | " + results.RRNA_AT_PLACEMENT
    s = next(r for r in rep["samples"] if r["job"] == "SRR37784535")
    assert (s["HQ"], s["MQ"], s["best_tier"]) == (1, 0, "HQ")
    assert checks(cc, "SRR37784535")["QC tier"]["result"] == "PASS"
    assert by["SRR37784535"]["tier"] == "HQ" and by["SRR37784535"]["verdict"] == "PASS"
    with open(out / "pilot_bins.tsv", newline="", encoding="utf-8-sig") as fh:
        row = next(r for r in csv.DictReader(fh, delimiter="\t") if r["job"] == "SRR37784535")
    assert (row["tier"], row["qc_tier"]) == ("HQ", "MQ")
    assert '"tier":"HQ"' in (out / "pilot_dashboard.html").read_text(encoding="utf-8").replace(" ", "")


@pytest.mark.parametrize("reasons, rule, tier", [
    (OLD_NO_RRNA, "", "HQ"),          # a table from before 18 Dec 2026 ("any" rule, no rule column)
    (NO_RRNA_18S, "all", "HQ"),       # checklist rule, only the 18S missing
    (NO_RRNA, "any", "HQ"),           # current reason under the default rule
    (NO_RRNA_ALL, "all", "MQ"),       # checklist rule, 28S and 5.8S missing too: an 18S is not enough
])
def test_placement_18s_and_the_rrna_rule(tmp, reasons, rule, tier):
    cfg, store = make_cfg(tmp)
    _phaeo_mq_no_rrna(cfg, store, reasons=reasons, rule=rule)
    _, cc, by = run(cfg, store)
    assert by["SRR37784535"]["tier"] == tier


def test_partial_18s_on_a_nuclear_contig_counts(tmp):
    # euk_qc counts a partial barrnap hit, so a partial 18S locus counts too
    cfg, store = make_cfg(tmp)
    _phaeo_mq_no_rrna(cfg, store, partial=True)
    _, cc, by = run(cfg, store)
    assert by["SRR37784535"]["tier"] == "HQ"


@pytest.mark.parametrize("n18s, reasons, nuclear", [
    (0, NO_RRNA, ("c1", "c2")),
    (1, NO_RRNA + " | chimera warning: x", ("c1", "c2")),
    (1, NO_RRNA, ("c2", "c3")),     # the 18S is on a contig euk_qc removed (e.g. foreign eukaryote)
    (1, NO_RRNA, None),             # no <bin>.nuclear.fa to check against
])
def test_mq_stays_mq_without_18s_or_with_another_reason(tmp, n18s, reasons, nuclear):
    cfg, store = make_cfg(tmp)
    _phaeo_mq_no_rrna(cfg, store, n18s=n18s, reasons=reasons, nuclear=nuclear)
    out, cc, by = run(cfg, store)
    assert by["SRR37784535"]["tier"] == "MQ"
    assert checks(cc, "SRR37784535")["QC tier"]["result"] == "WARN"
    rep = json.loads((out / "pilot_report.json").read_text(encoding="utf-8"))
    b = next(r for r in rep["bins"] if r["job"] == "SRR37784535" and r["bin"] == "bin.1")
    assert (b["tier"], b["qc_tier"], b["reasons"]) == ("MQ", "MQ", reasons)


def test_nuclear_18s_loci_counts_only_18s_of_the_bin_on_kept_contigs(tmp):
    loci = [{"bin": "b", "marker": "18S", "contig": "k1"}, {"bin": "b", "marker": "18S", "contig": "k1"},
            {"bin": "b", "marker": "18S", "contig": "k9"}, {"bin": "b", "marker": "16S_plastid", "contig": "k2"},
            {"bin": "x", "marker": "18S", "contig": "k2"}]
    assert results.nuclear_18s_loci(None, "b", loci) is None
    assert results.nuclear_18s_loci(tmp, "b", loci) is None          # no b.nuclear.fa
    (tmp / "b.nuclear.fa").write_text(">k1 depth=3\nACGT\n>k2\nACGT\n", encoding="utf-8")
    assert results.nuclear_18s_loci(tmp, "b", loci) == 2
    assert results.nuclear_18s_loci(tmp, "b", []) is None            # no loci.tsv


def _nb(name, tier, comp, cont, mb, ntax, ptax="", **kw):
    d = dict(kind="nuclear_bin", bin=name, tier=tier, completeness=str(comp), contamination=str(cont),
             nuclear_mb=str(mb), nuclear_taxon=ntax, plastid_taxon=ptax, nuclear_novelty="known_species",
             plastid_novelty="known_species" if ptax else "", call="known_species", novel_candidate="")
    d.update(kw)
    return d


def test_nannochloropsis_class_level_genome_beats_a_genus_named_fragment():
    # C1: the HQ genome's 18S stops at the class (expected); a small LQ bin's plastid names the genus
    rows = [_nb("bin.1", "HQ", 95, 2, 30, "Eustigmatophyceae"),
            _nb("bin.7", "LQ", 12, 1, 3.1, "", "Eustigmatophyceae / Nannochloropsis")]
    summ, _ = controls.check_control("ERR13834996", controls.CONTROLS["ERR13834996"],
                                     {"status": "done", "total_h": "5"}, rows, 46)
    assert summ["bin"] == "bin.1" and summ["verdict"] != "FAIL"
    # same tier and completeness: the genus-named bin breaks the tie
    rows = [_nb("bin.1", "HQ", 95, 2, 30, "Eustigmatophyceae"),
            _nb("bin.2", "HQ", 95, 2, 30, "Eustigmatophyceae / Nannochloropsis")]
    assert controls._target_bin(rows, "Nannochloropsis", "Eustigmatophyceae", True)["bin"] == "bin.2"
    # other controls keep the genus-named bin first (a class-only 18S can be another species)
    rows = [_nb("bin.1", "HQ", 95, 2, 27, "Bacillariophyceae"),
            _nb("bin.2", "LQ", 30, 1, 12, "Bacillariophyceae / Phaeodactylum")]
    assert controls._target_bin(rows, "Phaeodactylum", "Bacillariophyceae")["bin"] == "bin.2"


def test_18s_name_above_the_class_warns():
    # C2: the LCA of tied 18S hits stopped at 'Gyrista': the name stops above genus, so WARN
    lin = "Eukaryota;TSAR;Stramenopiles;Gyrista"
    rows = [_nb("bin.1", "HQ", 95, 2, 27, results._short(lin), "Bacillariophyceae / Phaeodactylum",
                lineage_18S=lin)]
    _, ch = controls.check_control("SRR37784535", controls.CONTROLS["SRR37784535"],
                                   {"status": "done"}, rows, 46)
    c = next(c for c in ch if c["check"] == "18S names the genus")
    assert c["result"] == "WARN" and "above the class" in c["detail"]
    # a different genus still fails
    rows[0].update(nuclear_taxon="Bacillariophyceae / Navicula",
                   lineage_18S="Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae;B_X;Naviculaceae;Navicula")
    _, ch = controls.check_control("SRR37784535", controls.CONTROLS["SRR37784535"],
                                   {"status": "done"}, rows, 46)
    assert next(c for c in ch if c["check"] == "18S names the genus")["result"] == "FAIL"


def test_plastid_circle_that_fits_is_chosen():
    # C3: two circles named as the genus; the one of the reference size is graded
    main = _nb("bin.1", "HQ", 95, 1, 27, "Bacillariophyceae / Phaeodactylum")
    circ = [dict(kind="organelle_circle", bin=f"ns1circ000{i}", tier="", organelle_kb=kb,
                 plastid_taxon="Bacillariophyceae / Phaeodactylum") for i, kb in ((1, "30.2"), (2, "117.5"))]
    _, ch = controls.check_control("SRR37784535", controls.CONTROLS["SRR37784535"],
                                   {"status": "done"}, [main] + circ, None)
    p = next(c for c in ch if c["check"] == "plastid recovered")
    assert p["result"] == "PASS" and p["observed"].startswith("ns1circ0002")
    # none fits: the closest is shown
    circ[1]["organelle_kb"] = "160.0"
    circ.append(dict(circ[0], bin="ns1circ0003", organelle_kb="90.0"))
    _, ch = controls.check_control("SRR37784535", controls.CONTROLS["SRR37784535"],
                                   {"status": "done"}, [main] + circ, None)
    p = next(c for c in ch if c["check"] == "plastid recovered")
    assert p["result"] == "WARN" and p["observed"].startswith("ns1circ0003")


def test_atomic_write_uses_a_temporary_name_of_its_own(tmp, monkeypatch):
    # C6: the runner and a `controls` command must not share one temporary file
    from pilot_runner import system
    seen = []
    real = system.os.replace

    def spy(src, dst):
        seen.append(Path(src).name)
        return real(src, dst)
    monkeypatch.setattr(system.os, "replace", spy)
    target = tmp / "out" / "pilot_report.md"
    system.atomic_write_text(target, "x")
    assert target.read_text(encoding="utf-8") == "x"
    assert seen and seen[0] != "pilot_report.md.tmp" and str(os.getpid()) in seen[0]
    assert not list(target.parent.glob("*.tmp"))


@pytest.mark.parametrize("exc", [OSError("disk full"), KeyboardInterrupt()])
def test_atomic_write_removes_its_temporary_file_on_failure(tmp, monkeypatch, exc):
    from pilot_runner import system
    target = tmp / "out" / "pilot_report.md"
    target.parent.mkdir(parents=True)
    target.write_text("old", encoding="utf-8")

    def fail(src, dst):
        raise exc
    monkeypatch.setattr(system.os, "replace", fail)
    with pytest.raises(type(exc)):
        system.atomic_write_text(target, "new")
    assert target.read_text(encoding="utf-8") == "old"
    assert not list(target.parent.glob("*.tmp"))
@pytest.mark.parametrize("mito_bp, result", [(45_495, "PASS"), (77_100, "PASS"), (25_000, "WARN")])
def test_phaeodactylum_mitochondrion_with_its_repeat_collapsed(tmp, mito_bp, result):
    # batch 0: the organelle track paired a 45.5 kb mitochondrion with the diatom bin. The
    # published genome is 77.4 kb, 35.5 kb of it one repeat region that short reads collapse.
    cfg, store = make_cfg(tmp)
    good_phaeo(cfg, store)
    root = cfg.results_dir / "SRR37784535"
    write_job(root,
              [qc("bin.1", "MQ", 95.4, 7.1, lineage="Bacillariophyceae", nuclear_bp=27_400_000,
                  plastid_bp=117_300, mitochondrion_bp=0)],
              [{"bin": "bin.1", "n_18S": 1, "nuclear_lineage": PHAEO,
                "nuclear_novelty": "known_species", "nuclear_best_identity": 100.0}],
              [placement("bin.1:18S_x:1", "18S", 100.0, PHAEO, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S")])
    write_organelles(root,
                     [{"file": "bin.15", "kind": "fragment", "category": "mitochondrion", "bp": mito_bp,
                       "mitochondrion_bp": mito_bp, "circular": False, "paired_bin": "bin.1",
                       "pair_basis": "only MQ bin of 3 in the sample, organelle 17x its depth"}],
                     [{"bin": "bin.1", "tier": "MQ", "paired_mitochondrion_bp": mito_bp,
                       "paired_mitochondrion_files": "bin.15"}])
    out, cc, by = run(cfg, store)
    m = checks(cc, "SRR37784535")["mitochondrion recovered"]
    assert m["result"] == result, m
    assert m["expected"] == "31-97 kb (reference 77.4, 41.9 with its repeats collapsed)"


def _bin(**kw):
    return {"bin": "bin.1", "kind": "nuclear_bin", "tier": "MQ", "completeness": "77.9", "contamination": "3.7",
            "nuclear_taxon": "", "plastid_taxon": "", "linked_18S_taxon": "", "ani_call": "", "ani_organism": "", **kw}


ANI_CHLAMY = {"ani_call": "known_species", "ani": "99.70", "ani_organism": "Chlamydomonas reinhardtii"}
LINKED_CHLAMY = {"linked_18S_taxon": "Chlorophyceae / Chlamydomonas", "linked_18S_identity": "100.0"}


@pytest.mark.parametrize("row, found", [
    (ANI_CHLAMY, True),                                     # the whole genome names it
    ({**ANI_CHLAMY, "ani_call": "new_species"}, False),     # below 95%: not a match
    ({**ANI_CHLAMY, "ani_organism": "Volvox carteri"}, False),
    (LINKED_CHLAMY, True),                                  # the 18S outside the bin names it
    ({**ANI_CHLAMY, "ani_organism": "Volvox carteri", **LINKED_CHLAMY}, False),   # its own genome wins
    ({"linked_18S_taxon": "Chlorophyceae"}, False),         # a linked class name is not enough
    ({**ANI_CHLAMY, "tier": "rejected"}, False),
])
def test_genus_from_whole_genome_or_linked_18s(row, found):
    b = controls._target_bin([_bin(**row)], "Chlamydomonas", "Chlorophyceae")
    assert (b is not None) == found


def _graded(**row):
    _, ch = controls.check_control("SRR7526649", controls.CONTROLS["SRR7526649"], {"status": "done"},
                                   [_bin(nuclear_mb="90.29", **row)], None)
    return {c["check"]: c for c in ch}


def test_chlamydomonas_named_by_ani_and_linked_18s():
    c = _graded(**ANI_CHLAMY, **LINKED_CHLAMY)
    assert c["expected genus recovered"]["result"] == "PASS"
    assert "99.70% ANI to Chlamydomonas reinhardtii; linked 18S" in c["expected genus recovered"]["detail"]
    assert c["18S names the genus"]["result"] == "PASS" and "(linked)" in c["18S names the genus"]["observed"]
    assert c["completeness %"]["result"] == "WARN"          # the other checks are graded as before


def test_ani_match_does_not_hide_a_wrong_18s():
    c = _graded(**ANI_CHLAMY, nuclear_taxon="Chlorophyceae / Volvox")
    assert c["expected genus recovered"]["result"] == "PASS" and c["18S names the genus"]["result"] == "FAIL"
    c = _graded(**ANI_CHLAMY, linked_18S_taxon="Chlorophyceae / Volvox")["18S names the genus"]
    assert c["result"] == "WARN" and c["detail"].endswith("names another group")
    # the real SRR7526649: unnamed relatives tie with C. reinhardtii, so the linked 18S stops at the class
    c = _graded(**ANI_CHLAMY, linked_18S_taxon="Chlorophyceae")["18S names the genus"]
    assert c["result"] == "WARN" and c["detail"].endswith("stops above genus")
    assert _graded(**ANI_CHLAMY)["18S names the genus"]["observed"] == "no 18S"


def test_linked_18s_is_shown_on_its_bin_not_as_a_bin(tmp):
    cfg, store = make_cfg(tmp)
    write_job(cfg.results_dir / "SRR7526649",
              [qc("bin.1", "MQ", 77.9, 3.7, lineage="Chlorophyceae", nuclear_bp=90_290_000)],
              [{"bin": "bin.1"}, {"bin": "bin.1__linked_18S", "n_18S": 1, "nuclear_lineage": CHLAMY,
                                  "nuclear_novelty": "known_species", "nuclear_best_identity": 100.0}], [], [])
    set_state(store, "SRR7526649", "done")
    out, cc, by = run(cfg, store)
    with open(out / "pilot_bins.tsv", newline="", encoding="utf-8-sig") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["job"] == "SRR7526649"]
    assert [r["bin"] for r in rows] == ["bin.1"]
    assert rows[0]["linked_18S_taxon"].endswith("Chlamydomonas") and rows[0]["nuclear_taxon"] == ""
    assert rows[0]["novelty"] == ""                         # naming only: no effect on novelty calls
    assert by["SRR7526649"]["bin"] == "bin.1"
