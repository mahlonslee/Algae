"""Cloud QC grades with the PC's own euk_qc code and runs every check the PC would
(second-pass review, 2026-12-22): [commands] reference_markers goes to the cloud too, EukCC is
asked for beside it, and a kit too old for a request refuses it instead of grading less."""
import json
import shutil
from pathlib import Path

import pytest

from conftest import PKGS
from test_remote_qc import cloud, make, run, state
from pilot_runner import cloud_qc, remote_qc

JOB = "SRR0000001"


def scan(sets):
    return ["{python}", "-m", "euk_qc", "scan-markers", "--bins", "{bins_dir}", "--out", "{out}",
            "--threads", "{threads}", "--lineage", *sets]


def busco(tmp, *names):
    d = tmp / "busco"
    for n in names:
        (d / n).mkdir(parents=True, exist_ok=True)
    return d


def request(tmp):
    return json.loads((tmp / "outbox" / f"{JOB}.qcreq.json").read_text())


# ---------------------------------------------------------------------------- the code fingerprint

def test_fingerprint_ignores_line_endings_caches_and_patch_leftovers(tmp):
    a, b = tmp / "a" / "pkg", tmp / "b" / "pkg"
    (a / "data").mkdir(parents=True)
    (a / "core.py").write_bytes(b"x = 1\ny = 2\n")
    (a / "data" / "seeds.gz").write_bytes(b"\x1f\x8b\x00\x01")
    shutil.copytree(a, b)
    (b / "core.py").write_bytes(b"x = 1\r\ny = 2\r\n")                # the PC's CRLF checkout
    (b / "__pycache__").mkdir()
    (b / "__pycache__" / "core.cpython-313.pyc").write_bytes(b"cache")
    (b / "core.py.orig").write_text("left by a patch tool")
    assert cloud_qc.code_fingerprint(a) == cloud_qc.code_fingerprint(b)
    (b / "core.py").write_bytes(b"x = 1\r\ny = 3\r\n")
    assert cloud_qc.code_fingerprint(a) != cloud_qc.code_fingerprint(b)
    (b / "core.py").write_bytes(b"x = 1\r\ny = 2\r\n")
    (b / "data" / "new_list.txt").write_text("a kept list")             # data counts too
    assert cloud_qc.code_fingerprint(a) != cloud_qc.code_fingerprint(b)


def test_request_and_result_carry_the_euk_qc_code(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=[JOB])
    want = cloud_qc.code_fingerprint(Path(PKGS) / "euk_qc")
    assert request(tmp)["euk_qc_code"] == want
    assert request(tmp)["package_version"] == 1, "a request without new features stays readable by an older kit"
    assert cloud(tmp, JOB, monkeypatch) == 0
    res = json.loads((tmp / "inbox" / f"{JOB}.qcres.json").read_text())
    assert res["status"] == "ok" and res["euk_qc_code"] == want == res["euk_qc_code_pc"]
    run(cfg, only=[JOB])
    assert state(cfg, JOB)["status"] == "done"


def test_cloud_refuses_other_euk_qc_code(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=[JOB])
    monkeypatch.setattr(cloud_qc, "code_fingerprint", lambda d: "0" * 64)   # an older copy in the cloud
    assert cloud(tmp, JOB, monkeypatch) == 1
    res = json.loads((tmp / "inbox" / f"{JOB}.qcres.json").read_text())
    assert res["status"] == "failed" and "euk_qc code" in res["error"]
    run(cfg, only=[JOB])
    st = state(cfg, JOB)
    assert st["status"] == "failed" and "euk_qc code" in st["error"], "a refusal is never graded"


def test_allow_code_mismatch_grades_and_records_both(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=[JOB])
    monkeypatch.setattr(cloud_qc, "code_fingerprint", lambda d: "0" * 64)
    assert cloud(tmp, JOB, monkeypatch, extra=["--allow-code-mismatch"]) == 0
    res = json.loads((tmp / "inbox" / f"{JOB}.qcres.json").read_text())
    assert res["euk_qc_code"] == "0" * 64 and res["euk_qc_code_pc"] != res["euk_qc_code"]


def test_a_pc_without_the_check_is_still_served(tmp, monkeypatch):
    # update the cloud kit first: requests from a PC that does not fingerprint yet still run
    monkeypatch.setattr(remote_qc, "euk_qc_code", lambda cfg: "")
    cfg = make(tmp)
    run(cfg, only=[JOB])
    assert request(tmp)["euk_qc_code"] == ""
    assert cloud(tmp, JOB, monkeypatch) == 0


# ---------------------------------------------------------------------------- reference markers

def ref_cfg(tmp, **over):
    return make(tmp, commands__markers=scan([str(tmp / "sets" / "stramenopiles_odb12.2")]),
                commands__reference_markers=scan([str(tmp / "sets" / "x_eukaryota" / "eukaryota_odb12.2")]),
                **over)


def test_reference_markers_go_to_the_cloud(tmp, monkeypatch):
    """Grading fix 3 tiers haptophytes and cryptophytes on the eukaryota table; with cloud QC the
    table used to be left out without a word."""
    cfg = ref_cfg(tmp)
    run(cfg, only=[JOB])
    spec = request(tmp)
    assert spec["reference_lineages"] == ["eukaryota_odb12.2"]
    assert spec["package_version"] == 2
    d = busco(tmp, "stramenopiles_odb12.2", "eukaryota_odb12.2")
    assert cloud(tmp, JOB, monkeypatch, extra=["--busco-dir", str(d)]) == 0
    run(cfg, only=[JOB])
    assert state(cfg, JOB)["status"] == "done"
    qc = cfg.results_dir / JOB / "qc"
    argv = json.loads((qc / "euk_qc" / "argv.json").read_text())
    assert "--reference-markers" in argv and "--reference-markers-format" in argv
    assert (qc / "reference_markers.out" / "lineages.tsv").read_text().strip() == "eukaryota_odb12.2"


def test_cloud_and_local_runs_get_the_same_flags_with_reference_markers(tmp, monkeypatch):
    (tmp / "local").mkdir()
    local = ref_cfg(tmp / "local", qc__remote=False)
    assert run(local, only=[JOB]) == 0
    want = json.loads((local.results_dir / JOB / "qc" / "euk_qc" / "argv.json").read_text())
    cfg = ref_cfg(tmp)
    run(cfg, only=[JOB])
    cloud(tmp, JOB, monkeypatch, extra=["--busco-dir", str(busco(tmp, "stramenopiles_odb12.2", "eukaryota_odb12.2"))])
    run(cfg, only=[JOB])
    got = json.loads((cfg.results_dir / JOB / "qc" / "euk_qc" / "argv.json").read_text())
    assert sorted(a for a in got if a.startswith("--")) == sorted(a for a in want if a.startswith("--"))


def test_a_missing_marker_set_in_the_cloud_fails_by_name(tmp, monkeypatch):
    cfg = ref_cfg(tmp)
    run(cfg, only=[JOB])
    d = busco(tmp, "stramenopiles_odb12.2")                      # no eukaryota set in the kit
    assert cloud(tmp, JOB, monkeypatch, extra=["--busco-dir", str(d)]) == 1
    res = json.loads((tmp / "inbox" / f"{JOB}.qcres.json").read_text())
    assert "eukaryota_odb12.2" in res["error"]


def test_an_older_kit_refuses_a_request_it_cannot_fully_run(tmp, monkeypatch):
    cfg = ref_cfg(tmp)
    run(cfg, only=[JOB])
    monkeypatch.setattr(cloud_qc, "PACKAGE_VERSIONS", (1,))
    assert cloud(tmp, JOB, monkeypatch, extra=["--busco-dir", str(busco(tmp, "stramenopiles_odb12.2",
                                                                       "eukaryota_odb12.2"))]) == 1
    res = json.loads((tmp / "inbox" / f"{JOB}.qcres.json").read_text())
    assert "package version 2" in res["error"]


def test_eukcc_is_asked_for_beside_the_reference_scan(tmp):
    run(ref_cfg(tmp, commands__eukcc=["eukcc", "folder"]), only=[JOB])
    req = request(tmp)
    assert req["eukcc"] is True and req["reference_lineages"] == ["eukaryota_odb12.2"]
    assert req["reference_markers"] == "", "the cloud runs the PC's scan, not compleasm as well"


# ---------------------------------------------------------------------------- the marker sets themselves

def marker_set(d, kept=None, crlf=False):
    (d / "hmms").mkdir(parents=True, exist_ok=True)
    for m in ("m1", "m2", "m3"):
        (d / "hmms" / f"{m}.hmm").write_text("HMM")
    nl = "\r\n" if crlf else "\n"
    (d / "scores_cutoff").write_text(nl.join(["m1\t10", "m2\t20", "m3\t30"]) + nl, newline="")
    if kept is not None:
        (d / "bacteria_blind.txt").write_text(nl.join(kept) + nl, newline="")
    return d


def test_lineage_fingerprint_sees_the_kept_list_not_line_endings(tmp):
    a = marker_set(tmp / "a" / "eukaryota_odb12.2", kept=["m1", "m2"])
    b = marker_set(tmp / "b" / "eukaryota_odb12.2", kept=["m2", "m1"], crlf=True)
    c = marker_set(tmp / "c" / "eukaryota_odb12.2")                      # no kept list: all markers
    assert cloud_qc.lineage_fingerprint(a) == cloud_qc.lineage_fingerprint(b)
    assert cloud_qc.lineage_fingerprint(a) != cloud_qc.lineage_fingerprint(c)
    assert cloud_qc.lineage_fingerprint(tmp / "missing") == ""


def test_cloud_refuses_a_marker_set_that_scores_differently(tmp, monkeypatch):
    pc_sets = tmp / "sets"
    marker_set(pc_sets / "stramenopiles_odb12.2")
    marker_set(pc_sets / "x_eukaryota" / "eukaryota_odb12.2", kept=["m1", "m2"])
    cfg = ref_cfg(tmp)
    run(cfg, only=[JOB])
    fp = request(tmp)["lineage_fingerprints"]
    assert set(fp) == {"stramenopiles_odb12.2", "eukaryota_odb12.2"} and all(fp.values())
    kit = tmp / "busco"
    marker_set(kit / "stramenopiles_odb12.2")
    marker_set(kit / "eukaryota_odb12.2")                                 # the kept list was left behind
    assert cloud(tmp, JOB, monkeypatch, extra=["--busco-dir", str(kit)]) == 1
    res = json.loads((tmp / "inbox" / f"{JOB}.qcres.json").read_text())
    assert "eukaryota_odb12.2" in res["error"] and "kept list" in res["error"]
    marker_set(kit / "eukaryota_odb12.2", kept=["m1", "m2"], crlf=True)   # the PC's copy: accepted
    assert cloud(tmp, JOB, monkeypatch, extra=["--busco-dir", str(kit)]) == 0
