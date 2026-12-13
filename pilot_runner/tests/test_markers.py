"""The completeness scanner in the qc step: [commands] markers running the real
`euk_qc scan-markers` (with a stand-in for the bm-scg-m4 scanner) and the real euk_qc."""

import csv
import json
from pathlib import Path

import pytest

from test_runner import make, network_ok, run, state  # noqa: F401  (fixture)

ROOT = Path(__file__).resolve().parents[2]
EUK_QC_SRC = ROOT / "euk_qc" / "src"
FAKE_SCG = ROOT / "euk_qc" / "tests" / "fake_bm_scg.py"


@pytest.mark.skipif(not FAKE_SCG.is_file(), reason="euk_qc is not next to pilot_runner")
@pytest.mark.parametrize("fmt", ["busco", "generic"])   # an older pilot.toml may say generic
def test_markers_command_scores_every_bin(tmp, fmt):
    lin = tmp / "busco" / "chlorophyta_odb12"
    (lin / "hmms").mkdir(parents=True)
    names = [f"m{i}" for i in range(5)]
    for m in names:
        (lin / "hmms" / f"{m}.hmm").write_text(f"HMMER3/f\nNAME  {m}\nLENG  100\n//\n")
    (lin / "scores_cutoff").write_text("".join(f"{m}\t50\n" for m in names))
    plan = tmp / "plan.json"
    plan.write_text(json.dumps({"ACGT": {"marker": "m0"}}))     # every random bin has ACGT
    cfg = make(tmp, paths__euk_qc_src=str(EUK_QC_SRC),
               env={"FAKE_STATE": str(tmp / "fake_state"), "BM_BM_SCG_M4": str(FAKE_SCG),
                    "FAKE_SCG_PLAN": str(plan)},
               commands__markers=["{python}", "-m", "euk_qc", "scan-markers", "--bins", "{bins_dir}",
                                  "--lineage", str(lin), "--out", "{out}", "--threads", "{threads}",
                                  "--min-len", "1", "--rescore", "off"],
               qc__diamond_db="", qc__taxdump="", qc__markers_format=fmt)
    assert run(cfg, only=["SRR0000001"]) == 0
    qc = cfg.results_dir / "SRR0000001" / "qc"
    rows = list(csv.DictReader(open(qc / "euk_qc" / "summary.tsv"), delimiter="\t"))
    assert rows
    for r in rows:
        assert r["tier"] != "unscored", r
        assert r["markers_total"] == "5"
        assert float(r["completeness"]) == pytest.approx(20.0)
    lineages = (qc / "markers.out" / "lineages.tsv").read_text()
    assert "chlorophyta_odb12" in lineages


def test_check_reports_the_marker_scanner(tmp):
    from pilot_runner.cli import _check_markers

    notes, problems = [], []
    _check_markers(make(tmp), notes, problems)
    assert any("every bin is 'unscored'" in n for n in notes) and not problems

    lin = tmp / "busco" / "chlorophyta_odb12"
    (lin / "hmms").mkdir(parents=True)
    (lin / "hmms" / "m0.hmm").write_text("NAME  m0\n//\n")
    missing = tmp / "busco" / "stramenopiles_odb12"
    cmd = ["{python}", "-m", "euk_qc", "scan-markers", "--bins", "{bins_dir}", "--out", "{out}",
           "--lineage", str(lin), str(missing), "--threads", "{threads}"]
    cfg = make(tmp, commands__markers=cmd, env={"BM_BM_SCG_M4": str(tmp / "nope.exe")})
    notes, problems = [], []
    _check_markers(cfg, notes, problems)
    assert any("chlorophyta_odb12 has no scores_cutoff" in p for p in problems)
    assert any("stramenopiles_odb12 has no hmms" in p for p in problems)
    assert any("bm-scg: NOT FOUND" in p for p in problems)

    (lin / "scores_cutoff").write_text("m0 50\n")
    (missing / "hmms").mkdir(parents=True)
    (missing / "hmms" / "m1.hmm").write_text("NAME  m1\n//\n")
    (missing / "scores_cutoff").write_text("m1 50\n")
    (tmp / "nope.exe").write_text("")
    notes, problems = [], []
    _check_markers(cfg, notes, problems)
    assert problems == []
    assert "marker set chlorophyta_odb12: 1 profiles" in notes
