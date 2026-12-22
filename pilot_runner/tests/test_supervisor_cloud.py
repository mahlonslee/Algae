"""The supervisor with [qc] remote = true: a job whose QC is with a cloud session is parked, not
handed to a worker again and again, and never holds a lane while it waits."""
import threading
import time

import pytest

from test_remote_qc import cloud
from test_supervisor import NAMES, count, make, setup, state, wait_for
from pilot_runner import stages


@pytest.fixture(autouse=True)
def network_ok(monkeypatch):
    monkeypatch.setattr(stages, "network_up", lambda hosts: True)


def remote_setup(tmp, n, wait_minutes=0, **over):
    return setup(tmp, n=n, qc__remote=True, qc__remote_outbox=str(tmp / "outbox"),
                 qc__remote_inbox=str(tmp / "inbox"), qc__remote_wait_minutes=wait_minutes, **over)


def spy_spawns(s):
    spawned = []
    orig = s._spawn

    def spawn(job, role):
        spawned.append((job.name, role))
        orig(job, role)
    s._spawn = spawn
    return spawned


def run_with_timeout(s, seconds):
    out = {}
    t = threading.Thread(target=lambda: out.setdefault("rc", s.run()), daemon=True)
    t.start()
    t.join(seconds)
    if t.is_alive():
        s.stopping = True           # let the test end; the assertion below reports the hang
        s.memo["breaker"] = "test timeout"
        t.join(30)
    return out.get("rc")


def test_jobs_at_the_cloud_are_not_started_again(tmp, monkeypatch):
    cfg, _ = remote_setup(tmp, n=4)
    s = make(cfg, cooldown_s=0.2)
    spawned = spy_spawns(s)
    assert run_with_timeout(s, 60) == 0, "the supervisor must end when only cloud QC is left"
    for name in NAMES[:4]:
        st = state(cfg, name)
        assert st["stages"]["qc"]["status"] == "remote" and st["status"] == "pending", (name, st)
    lanes = [n for n, r in spawned if r == "lane"]
    assert sorted(lanes) == sorted(NAMES[:4]), spawned          # one lane worker per job, no repeats
    assert count(tmp, "bm-graph") == 4
    status = (cfg.data / "supervisor" / "status.json").read_text()
    assert '"cloud_qc": 4' in status

    # the results come back: the next run finishes every job, each with one more lane worker
    for name in NAMES[:4]:
        assert cloud(tmp, name, monkeypatch) == 0
    s2 = make(cfg, cooldown_s=0.2)
    spawned2 = spy_spawns(s2)
    assert run_with_timeout(s2, 60) == 0
    assert all(state(cfg, n)["status"] == "done" for n in NAMES[:4])
    assert sorted(n for n, r in spawned2 if r == "lane") == sorted(NAMES[:4])
    assert count(tmp, "bm-graph") == 4                          # nothing assembled again


def test_a_lane_is_not_held_while_the_cloud_works(tmp):
    # remote_wait_minutes is the plain runner's wait after its last job; a worker must not use it
    # to sit on its lane, or with two jobs at the cloud no lane would be left for assembly
    cfg, _ = remote_setup(tmp, n=4, wait_minutes=0.1)
    s = make(cfg, cooldown_s=0.2)
    t0 = time.monotonic()
    assert run_with_timeout(s, 90) == 0
    took = time.monotonic() - t0
    assert all(state(cfg, n)["stages"]["qc"]["status"] == "remote" for n in NAMES[:4])
    assert count(tmp, "bm-graph") == 4
    # the 6 s wait happens once, at the end, in the supervisor; not once per pair of jobs
    assert took < 6 + 25, took


def test_a_result_that_comes_back_during_the_wait_is_finished(tmp, monkeypatch):
    cfg, _ = remote_setup(tmp, n=1, wait_minutes=2)
    s = make(cfg, cooldown_s=0.2, only=[NAMES[0]])
    out = {}
    t = threading.Thread(target=lambda: out.setdefault("rc", s.run()), daemon=True)
    t.start()
    assert wait_for(lambda: state(cfg, NAMES[0])["stages"]["qc"]["status"] == "remote", 60)
    assert cloud(tmp, NAMES[0], monkeypatch) == 0
    assert wait_for(lambda: state(cfg, NAMES[0])["status"] == "done", 60)
    t.join(60)
    assert not t.is_alive() and out["rc"] == 0       # ends as soon as nothing is left at the cloud


@pytest.mark.parametrize("damage", ["sha256", "cloud_failed", "missing_summary"])
def test_a_bad_cloud_result_fails_the_job_once(tmp, monkeypatch, damage):
    """A result that is in the inbox but cannot be taken in fails the job (StageError in
    remote_qc.take_result); it is not left at qc 'remote' to be handed out after every cooldown."""
    import json
    import tarfile
    cfg, _ = remote_setup(tmp, n=1)
    name = NAMES[0]
    s = make(cfg, cooldown_s=0.2, only=[name])
    assert run_with_timeout(s, 60) == 0
    assert cloud(tmp, name, monkeypatch) == 0
    res_json, res_tar = tmp / "inbox" / f"{name}.qcres.json", tmp / "inbox" / f"{name}.qcres.tar.gz"
    if damage == "sha256":
        with open(res_tar, "ab") as fh:
            fh.write(b"x")
    elif damage == "cloud_failed":
        res = json.loads(res_json.read_text())
        res_json.write_text(json.dumps(dict(res, status="failed", error="DIAMOND ran out of memory")))
    else:   # a well-formed package without euk_qc/summary.tsv
        import hashlib
        with tarfile.open(res_tar, "w:gz") as tar:
            pass
        res = json.loads(res_json.read_text())
        res_json.write_text(json.dumps(dict(res, sha256=hashlib.sha256(res_tar.read_bytes()).hexdigest())))
    s2 = make(cfg, cooldown_s=0.2, only=[name])
    spawned = spy_spawns(s2)
    assert run_with_timeout(s2, 60) == 0
    st = state(cfg, name)
    assert st["status"] == "failed" and st["stages"]["qc"]["status"] == "failed", st
    assert spawned == [(name, "lane")]                  # one worker took it in and failed it; no loop
    assert count(tmp, "bm-graph") == 1


def test_an_unreadable_result_note_leaves_the_job_parked(tmp, monkeypatch):
    """A result whose .qcres.json cannot be read (cut off in the copy) does not count as back:
    the job stays at the cloud, no worker is started for it, and the supervisor still ends."""
    cfg, _ = remote_setup(tmp, n=1)
    name = NAMES[0]
    assert run_with_timeout(make(cfg, cooldown_s=0.2, only=[name]), 60) == 0
    assert cloud(tmp, name, monkeypatch) == 0
    res_json = tmp / "inbox" / f"{name}.qcres.json"
    res_json.write_text(res_json.read_text()[:20])
    s = make(cfg, cooldown_s=0.2, only=[name])
    spawned = spy_spawns(s)
    assert run_with_timeout(s, 60) == 0
    assert spawned == [] and state(cfg, name)["stages"]["qc"]["status"] == "remote"
