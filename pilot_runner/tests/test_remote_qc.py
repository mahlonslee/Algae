"""[qc] remote = true: the PC writes a request package, a cloud session returns a result package,
and the runner finishes the job when it is back. The cloud side is the real cloud_qc module,
run with the fake tools."""
import json
import sys
import tarfile
from pathlib import Path

import pytest

from conftest import FAKE, PKGS, base_config
from pilot_runner import cloud_qc, remote_qc, stages
from pilot_runner.config import ConfigError, config_from_dict
from pilot_runner.jobs import build_jobs, select_jobs
from pilot_runner.runner import Runner
from pilot_runner.state import StateStore


def make(tmp, **over):
    raw = base_config(tmp)
    raw["qc"].update(remote=True, remote_outbox=str(tmp / "outbox"), remote_inbox=str(tmp / "inbox"))
    for key, val in over.items():
        sec, _, name = key.partition("__")
        raw.setdefault(sec, {})[name] = val
    return config_from_dict(raw)


def run(cfg, only=None, **kw):
    jobs = build_jobs(cfg)
    sel = select_jobs(jobs, cfg, only=only)
    return Runner(cfg, sel, all_jobs=jobs, **kw).run()


def state(cfg, job):
    return StateStore(cfg.state_dir).load(job)


@pytest.fixture(autouse=True)
def network_ok(monkeypatch):
    monkeypatch.setattr(stages, "network_up", lambda hosts: True)


def cloud(tmp, job, monkeypatch, *, extra=()):
    """What a cloud session does: run cloud_qc on the request, writing to the inbox."""
    monkeypatch.setenv("PYTHONPATH", PKGS)
    monkeypatch.setenv("FAKE_STATE", str(tmp / "fake_state"))
    req = tmp / "outbox" / f"{job}.qcreq.tar.gz"
    assert req.is_file()
    return cloud_qc.main(["--request", str(req), "--inbox", str(tmp / "inbox"), "--work", str(tmp / "cloud" / job),
                          "--diamond", sys.executable, "--diamond-db", str(tmp / "refs"),
                          "--taxdump", str(tmp / "taxdump"), "--threads", "1", *extra])


def test_qc_waits_for_the_cloud_then_finishes(tmp, monkeypatch):
    cfg = make(tmp)
    assert run(cfg, only=["SRR0000001"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["stages"]["qc"]["status"] == "remote" and st["stages"]["qc"]["attempts"] == 0
    assert st["stages"]["place"]["status"] == "pending" and st["status"] == "pending"
    assert any("cloud QC request" in h for h in st["history"])
    spec = json.loads((tmp / "outbox" / "SRR0000001.qcreq.json").read_text())
    assert spec["candidates"] == ["bin.1.fa", "bin.2.fa"] and spec["organelle_files"] == ["ns1circ0001.fa"]
    with tarfile.open(tmp / "outbox" / "SRR0000001.qcreq.tar.gz") as tar:
        names = tar.getnames()
    assert "bins/bin.1.fa" in names and "organelle_candidates/ns1circ0001.fa" in names and "job.json" in names
    assert "contig_depth.tsv" in names
    assert (cfg.work / "SRR0000001" / "bin").is_dir(), "scratch is kept while the cloud works"

    # a second run before the result is back does nothing to the job
    assert run(cfg, only=["SRR0000001"]) == 0
    assert state(cfg, "SRR0000001")["stages"]["qc"]["status"] == "remote"

    assert cloud(tmp, "SRR0000001", monkeypatch) == 0
    res = json.loads((tmp / "inbox" / "SRR0000001.qcres.json").read_text())
    assert res["status"] == "ok" and res["request_id"] == spec["request_id"]
    assert run(cfg, only=["SRR0000001"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done", st
    qc = st["stages"]["qc"]
    assert qc["attempts"] == 1 and qc["facts"]["tiers"] == {"HQ": 1, "rejected": 1}
    assert qc["facts"]["pass"] == ["bin.1"] and qc["facts"]["organelles"] == {"plastid": 1}
    assert qc["facts"]["remote"]["request_id"] == spec["request_id"]
    out = cfg.results_dir / "SRR0000001" / "qc"
    for f in ("diamond.tsv", "euk_qc/summary.tsv", "organelles/organelles.tsv", "cloud_qc.log"):
        assert (out / f).is_file(), f
    assert (cfg.results_dir / "SRR0000001" / "placement" / "bins.tsv").is_file()
    assert not list((tmp / "outbox").glob("*.qcreq.*")) and not list((tmp / "inbox").glob("*.qcres.*"))
    assert len(list((tmp / "outbox" / "taken").iterdir())) == 4


def test_cloud_runs_the_pcs_euk_qc_arguments(tmp, monkeypatch):
    """euk_qc run gets the same flags, in the same order, as a local run (paths aside)."""
    (tmp / "local").mkdir()
    local = make(tmp / "local", qc__remote=False)
    assert run(local, only=["SRR0000001"]) == 0
    want = json.loads((local.results_dir / "SRR0000001" / "qc" / "euk_qc" / "argv.json").read_text())
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    cloud(tmp, "SRR0000001", monkeypatch)
    run(cfg, only=["SRR0000001"])
    got = json.loads((cfg.results_dir / "SRR0000001" / "qc" / "euk_qc" / "argv.json").read_text())
    assert [a for a in got if a.startswith("--")] == [a for a in want if a.startswith("--")]


def test_next_job_assembles_while_the_cloud_works(tmp, monkeypatch):
    cfg = make(tmp)
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    for job in ("SRR0000001", "SRR0000004"):
        assert state(cfg, job)["stages"]["bin"]["status"] == "done"
        assert state(cfg, job)["stages"]["qc"]["status"] == "remote"
    cloud(tmp, "SRR0000004", monkeypatch)
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    assert state(cfg, "SRR0000004")["status"] == "done"
    assert state(cfg, "SRR0000001")["stages"]["qc"]["status"] == "remote"


def test_result_is_taken_in_after_a_later_job(tmp, monkeypatch):
    """A result that comes back while later jobs run is taken in after the next job finishes."""
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    cloud(tmp, "SRR0000001", monkeypatch)
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    assert state(cfg, "SRR0000001")["status"] == "done"


def test_damaged_result_fails_the_step(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    cloud(tmp, "SRR0000001", monkeypatch)
    with open(tmp / "inbox" / "SRR0000001.qcres.tar.gz", "ab") as fh:
        fh.write(b"x")
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "sha256" in st["error"]
    assert (tmp / "inbox" / "SRR0000001.qcres.tar.gz").exists(), "kept so it can be copied again"


def test_failed_cloud_run_fails_the_step_and_retry_asks_again(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    first = json.loads((tmp / "outbox" / "SRR0000001.qcreq.json").read_text())["request_id"]
    # the cloud's taxdump is not the PC's: cloud_qc refuses, and says so in the result
    (tmp / "cloud_taxdump").mkdir()
    (tmp / "cloud_taxdump" / "nodes.dmp").write_text("other")
    monkeypatch.setenv("PYTHONPATH", PKGS)
    monkeypatch.setenv("FAKE_STATE", str(tmp / "fake_state"))
    assert cloud_qc.main(["--request", str(tmp / "outbox" / "SRR0000001.qcreq.tar.gz"),
                          "--inbox", str(tmp / "inbox"), "--work", str(tmp / "cloud" / "x"),
                          "--diamond", sys.executable, "--diamond-db", str(tmp / "refs"),
                          "--taxdump", str(tmp / "cloud_taxdump")]) == 1
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "not the PC's" in st["error"]
    run(cfg, only=["SRR0000001"], retry_failed=True)
    st = state(cfg, "SRR0000001")
    assert st["stages"]["qc"]["status"] == "remote"
    again = json.loads((tmp / "outbox" / "SRR0000001.qcreq.json").read_text())["request_id"]
    assert again != first


def test_stale_result_is_ignored(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    cloud(tmp, "SRR0000001", monkeypatch)
    res = tmp / "inbox" / "SRR0000001.qcres.json"
    d = json.loads(res.read_text())
    d["request_id"] = "SRR0000001-old"
    res.write_text(json.dumps(d))
    run(cfg, only=["SRR0000001"])
    assert state(cfg, "SRR0000001")["stages"]["qc"]["status"] == "remote"


def test_remote_needs_folders():
    raw = {"paths": {"shortlist": "x", "work": "w", "data": "d"},
           "commands": {k: ["x"] for k in ("prefetch", "fasterq_dump", "probe", "stream", "assemble", "bin")},
           "qc": {"remote": True}}
    with pytest.raises(ConfigError, match="remote_outbox"):
        config_from_dict(raw)


def test_tiara_with_remote_fails_clearly(tmp):
    cfg = make(tmp, commands__tiara=["{python}", FAKE, "tiara", "-i", "{query}", "-o", "{out}"])
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "Tiara" in st["error"]


def test_local_qc_is_unchanged_by_default(tmp):
    raw = base_config(tmp)
    cfg = config_from_dict(raw)
    assert cfg.raw["qc"]["remote"] is False
    assert run(cfg, only=["SRR0000001"]) == 0
    assert state(cfg, "SRR0000001")["status"] == "done"
    assert not (tmp / "outbox").exists()


def test_lineage_names_from_markers_command():
    cmd = ["{python}", "-m", "euk_qc", "scan-markers", "--bins", "{bins_dir}", "--lineage",
           "D:\\busco\\x_chlorophyta\\chlorophyta_odb12.2", "D:\\busco\\x_rhodophyta\\rhodophyta_odb12.2",
           "--threads", "4"]
    assert remote_qc._lineage_names(cmd) == ["chlorophyta_odb12.2", "rhodophyta_odb12.2"]
