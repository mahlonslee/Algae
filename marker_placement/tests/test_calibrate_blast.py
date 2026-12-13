"""Calibration end to end with BLAST+ on the bundled PR2 extract.

Skipped when BLAST+ is not installed. The work folder contains spaces.
"""

from __future__ import annotations

import json

import pytest

from algae_markers.calibrate import CalibrateParams, run_trials, select_queries
from algae_markers.cli import main as cli_main
from algae_markers.refdb import RefSet, build_refset, iter_pr2
from algae_markers.taxonomy import RANK_INDEX
from algae_markers.tools import Toolbox
from synth import DATA

TOOLS = Toolbox()
pytestmark = pytest.mark.skipif(not TOOLS.available("blastn", "makeblastdb"), reason="BLAST+ is needed")


@pytest.fixture(scope="module")
def ref18s(tmp_path_factory):
    root = tmp_path_factory.mktemp("calib refs") / "ref sets"
    build_refset(root / "18S", "18S", iter_pr2(DATA / "pr2_mini.fasta.gz", "18S"), TOOLS, "pr2_mini",
                 min_length=1200, align_backbone=False, log=lambda *_: None)
    return root


def test_trials_hide_the_right_taxa(ref18s, tmp_path):
    ref = RefSet.load(ref18s / "18S")
    p = CalibrateParams(per_group=6, first_pass_targets=5, min_remaining=3, threads=2)
    queries = select_queries(ref, p, log=lambda *_: None)
    assert {"green_algae", "other_ochrophytes"} <= {q.group for q in queries}
    # A 5-hit first pass is always saturated, so the second pass (BLAST with
    # -negative_seqidlist) must run for the coarser hiding levels.
    trials = run_trials(ref, queries, TOOLS, tmp_path / "work dir", p, log=lambda *_: None)
    assert any(t.second_pass for t in trials)
    qlin = {q.rid: q.lineage for q in queries}
    for t in trials:
        if not t.best_ref:
            continue
        lin, best = qlin[t.query], ref.taxonomy[t.best_ref]
        assert t.best_ref != t.query
        if t.hidden != "self":
            d = RANK_INDEX[t.hidden] + 1
            assert best[:d] != lin[:d], (t.hidden, t.query, t.best_ref)


def test_cli_calibrate(ref18s, tmp_path, capsys):
    out = tmp_path / "calib out"
    rc = cli_main(["calibrate", "--refs", str(ref18s), "--marker", "18S", "--out", str(out),
                   "--per-group", "15", "--threads", "2"])
    assert rc == 0
    th = json.loads((out / "thresholds.json").read_text(encoding="utf-8"))["18S"]
    vals = [th[r] for r in ("species", "genus", "family", "order", "class")]
    assert vals == sorted(vals, reverse=True)
    report = json.loads((out / "calibration_18S.json").read_text(encoding="utf-8"))
    assert set(report["cross_validated"]) == {"pooled", "by_group", "old", "balanced_by_group"}
    assert (out / "trials_18S.tsv").exists()
    assert report["current_thresholds_scored_in_sample"] is not None
    # Refit from the saved trials without BLAST.
    assert cli_main(["calibrate", "--refs", str(ref18s), "--marker", "18S", "--out", str(out),
                     "--reuse-trials"]) == 0
    # A reference built with the calibrated file keeps it.
    rc = cli_main(["build-ref", "--pr2", str(DATA / "pr2_mini.fasta.gz"), "--out", str(tmp_path / "r2"),
                   "--markers", "18S", "--thresholds", str(out / "thresholds.json")])
    assert rc == 0
    meta = json.loads((tmp_path / "r2" / "18S" / "meta.json").read_text(encoding="utf-8"))
    assert meta["thresholds_source"] == "file"
    assert meta["source"].startswith("PR2")
    assert RefSet.load(tmp_path / "r2" / "18S").thresholds.genus == th["genus"]
