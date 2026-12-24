"""Worker mode: `run --worker --only JOB`, several runners on one data folder, one job each.

A supervisor starts the workers. These tests cover what a worker must and must not do so
that workers never disturb each other or a plain runner.
"""
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from conftest import base_config, calls, write_toml
from pilot_runner import stages
from pilot_runner.config import config_from_dict
from pilot_runner.jobs import build_jobs, select_jobs
from pilot_runner.runner import Runner, active_workers, worker_lock_path
from pilot_runner.state import StateStore
from pilot_runner.system import RunnerLock

SRC = str(Path(__file__).resolve().parents[1] / "src")
A, B = "SRR0000001", "SRR0000004"


def make(tmp, **over):
    raw = base_config(tmp)
    for key, val in over.items():
        sec, _, name = key.partition("__")
        raw.setdefault(sec, {})[name] = val
    return config_from_dict(raw)


def worker(cfg, job, **kw):
    jobs = build_jobs(cfg)
    return Runner(cfg, select_jobs(jobs, cfg, only=[job]), all_jobs=jobs, worker=True, **kw)


def state(cfg, job):
    return StateStore(cfg.state_dir).load(job)


def count(tmp, tool):
    return sum(1 for c in calls(tmp) if c["tool"] == tool)


def cli(tmp, raw, *args):
    path = tmp / "pilot.toml"
    write_toml(path, raw)
    env = dict(os.environ, PYTHONPATH=SRC + os.pathsep + os.environ.get("PYTHONPATH", ""))
    return subprocess.Popen([sys.executable, "-m", "pilot_runner", *args, "--config", str(path)], env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


@pytest.fixture(autouse=True)
def network_ok(monkeypatch):
    monkeypatch.setattr(stages, "network_up", lambda hosts: True)


# --------------------------------------------------------------------------- two at once

def test_two_workers_share_one_data_folder(tmp):
    raw = base_config(tmp)
    raw["env"]["FAKE_SLEEP"] = "bm-graph:3"          # long enough that the two overlap
    cfg = config_from_dict(raw)
    pa = cli(tmp, raw, "run", "--worker", "--only", A)
    pb = cli(tmp, raw, "run", "--worker", "--only", B)
    end = time.monotonic() + 30
    both = False
    while time.monotonic() < end and pa.poll() is None and pb.poll() is None:
        if set(active_workers(cfg)) == {A, B}:
            both = True
            break
        time.sleep(0.05)
    outa, _ = pa.communicate(timeout=120)
    outb, _ = pb.communicate(timeout=120)
    assert both, "the two workers never ran at the same time"
    assert pa.returncode == 0, outa
    assert pb.returncode == 0, outb
    for job in (A, B):
        st = state(cfg, job)
        assert st["status"] == "done", outa + outb
        assert all(st["stages"][s]["attempts"] == 1 for s in st["stages"])
        assert (cfg.results_dir / job / "bins" / "kept_bins").is_dir()
        assert (cfg.logs_dir / job / "runner.log").is_file()       # one runner log per worker
        assert not (cfg.work / job).exists()                       # its scratch is emptied
    assert not (cfg.logs_dir / "runner.log").exists()
    assert not (cfg.data / "pilot_summary.tsv").exists()           # the supervisor writes it, once
    assert not (cfg.data / "report").exists()
    assert active_workers(cfg) == []                               # locks are let go


def test_same_job_twice_is_refused(tmp):
    cfg = make(tmp)
    cfg.data.mkdir(parents=True)
    lock = RunnerLock(worker_lock_path(cfg, A))
    assert lock.acquire()
    try:
        assert worker(cfg, A).run() == 3
        assert active_workers(cfg) == [A]
    finally:
        lock.release()
    assert state(cfg, A)["status"] == "pending"


# --------------------------------------------------------------------------- beside a plain runner

def test_worker_refuses_beside_a_plain_runner(tmp):
    cfg = make(tmp)
    cfg.data.mkdir(parents=True)
    plain = RunnerLock(cfg.data / "runner.lock")
    assert plain.acquire()
    try:
        assert worker(cfg, A).run() == 3
    finally:
        plain.release()
    assert count(tmp, "prefetch") == 0
    assert active_workers(cfg) == []          # its own job lock was let go again


def test_plain_runner_and_reset_refuse_beside_a_worker(tmp):
    raw = base_config(tmp)
    cfg = config_from_dict(raw)
    cfg.data.mkdir(parents=True)
    held = RunnerLock(worker_lock_path(cfg, B))
    assert held.acquire()
    try:
        jobs = build_jobs(cfg)
        assert Runner(cfg, select_jobs(jobs, cfg, only=[A]), all_jobs=jobs).run() == 3
        p = cli(tmp, raw, "reset", A)
        out, _ = p.communicate(timeout=60)
        assert p.returncode == 3, out
        assert "workers are running" in out
    finally:
        held.release()
    assert count(tmp, "prefetch") == 0
    # with the worker gone, the plain runner works as ever
    jobs = build_jobs(cfg)
    assert Runner(cfg, select_jobs(jobs, cfg, only=[A]), all_jobs=jobs).run() == 0
    assert state(cfg, A)["status"] == "done"


# --------------------------------------------------------------------------- shared files left alone

def test_worker_obeys_stop_and_leaves_it(tmp):
    cfg = make(tmp)
    cfg.data.mkdir(parents=True)
    cfg.stop_file.write_text("")
    assert worker(cfg, A).run() == 0
    assert cfg.stop_file.exists()                       # a plain runner would have deleted it
    assert count(tmp, "bm-graph") == 0
    assert state(cfg, A)["stages"]["assemble"]["status"] == "pending"
    cfg.stop_file.unlink()
    assert worker(cfg, A).run() == 0
    assert state(cfg, A)["status"] == "done"


def test_worker_tidies_only_its_own_job(tmp):
    cfg = make(tmp)
    other_partial = cfg.work / B / "assemble.partial"       # another worker's step in progress
    other_partial.mkdir(parents=True)
    (other_partial / "half.gfa").write_text("S")
    own_partial = cfg.work / A / "assemble.partial"         # this job's leftover from a crash
    own_partial.mkdir(parents=True)
    (own_partial / "stale").write_text("x")
    other_aside = cfg.results_dir / f"{B}.old"              # another worker's archive being replaced
    other_aside.mkdir(parents=True)
    assert worker(cfg, A).run() == 0
    assert state(cfg, A)["status"] == "done"
    assert (other_partial / "half.gfa").is_file()
    assert other_aside.is_dir()
    assert not (cfg.work / A).exists()


def test_worker_reclaims_failed_scratch_only_with_that_jobs_lock(tmp):
    cfg = make(tmp)
    store = StateStore(cfg.state_dir)
    store.update(B, lambda st: st.update(status="failed", error="bin: test"))
    left = cfg.work / B / "assemble"
    left.mkdir(parents=True)
    w = worker(cfg, A)
    busy = RunnerLock(worker_lock_path(cfg, B))             # B is being retried by another worker
    assert busy.acquire()
    try:
        assert w.reclaim_scratch() is False
        assert left.is_dir()
    finally:
        busy.release()
    assert w.reclaim_scratch() is True
    assert not (cfg.work / B).exists()
    assert active_workers(cfg) == []


# --------------------------------------------------------------------------- download only

def test_until_fetch_downloads_and_stops(tmp):
    cfg = make(tmp)
    assert worker(cfg, A, until="fetch").run() == 0
    st = state(cfg, A)
    assert st["status"] == "pending"
    assert st["stages"]["fetch"]["status"] == "done"
    assert st["stages"]["assemble"]["status"] == "pending"
    assert (cfg.work / A / "fetch" / f"{A}_1.fastq").is_file()      # the reads wait for a lane
    assert count(tmp, "bm-graph") == 0
    assert worker(cfg, A, until="fetch").run() == 0                 # nothing left to do
    assert count(tmp, "prefetch") == 1
    assert worker(cfg, A).run() == 0                                # the lane takes it from the reads
    st = state(cfg, A)
    assert st["status"] == "done"
    assert st["stages"]["fetch"]["attempts"] == 1
    assert count(tmp, "prefetch") == 1
    assert worker(cfg, A, until="fetch").run() == 0                 # a finished job is left alone
    assert state(cfg, A)["status"] == "done"


def test_until_fetch_fetches_again_when_the_reads_are_gone(tmp):
    cfg = make(tmp)
    assert worker(cfg, A, until="fetch").run() == 0
    import shutil
    shutil.rmtree(cfg.work / A)
    assert worker(cfg, A, until="fetch").run() == 0
    assert (cfg.work / A / "fetch" / f"{A}_1.fastq").is_file()
    assert state(cfg, A)["stages"]["fetch"]["attempts"] == 2


# --------------------------------------------------------------------------- failure and arguments

def test_worker_failure_is_in_the_state_file_and_retry_works(tmp):
    cfg = make(tmp, env__FAKE_FAIL="bm-graph:1")
    assert worker(cfg, A).run() == 0             # exit code 0: the outcome is read from the state file
    st = state(cfg, A)
    assert st["status"] == "failed" and st["stages"]["assemble"]["status"] == "failed"
    assert worker(cfg, A).run() == 0             # a failed job is not picked up again by itself
    assert count(tmp, "bm-graph") == 1
    assert worker(cfg, A, retry_failed=True).run() == 0
    assert state(cfg, A)["status"] == "done"


def test_worker_arguments(tmp):
    raw = base_config(tmp)
    cfg = config_from_dict(raw)
    for args in (["run", "--worker"],
                 ["run", "--worker", "--only", A, B],
                 ["run", "--worker", "--only", A, "--limit", "1"],
                 ["run", "--until", "fetch", "--only", A],
                 ["run", "--worker", "--only", "SRR9999999"]):
        p = cli(tmp, raw, *args)
        out, _ = p.communicate(timeout=60)
        assert p.returncode == 2, (args, out)
    assert count(tmp, "prefetch") == 0
    jobs = build_jobs(cfg)
    with pytest.raises(ValueError):
        Runner(cfg, select_jobs(jobs, cfg, only=[A, B]), all_jobs=jobs, worker=True)
    with pytest.raises(ValueError):
        Runner(cfg, select_jobs(jobs, cfg, only=[A]), all_jobs=jobs, until="fetch")


def test_download_only_worker_puts_off_a_download_that_does_not_fit(tmp, monkeypatch):
    """It neither waits for hours nor fails the job: the supervisor tries again later."""
    cfg = make(tmp, run__disk_wait_hours=1.0)
    monkeypatch.setattr(stages, "free_gb", lambda path: 0.0)
    t0 = time.monotonic()
    assert worker(cfg, A, until="fetch").run() == 0
    assert time.monotonic() - t0 < 30
    st = state(cfg, A)
    assert st["status"] == "pending" and st["stages"]["fetch"]["status"] == "pending"


def test_reclaim_writes_its_note_under_the_jobs_lock(tmp, monkeypatch):
    cfg = make(tmp)
    store = StateStore(cfg.state_dir)
    store.update(B, lambda st: st.update(status="failed", error="bin: test"))
    (cfg.work / B / "assemble").mkdir(parents=True)
    w = worker(cfg, A)
    held = []
    real = w.store.note

    def note(job, text):
        probe = RunnerLock(worker_lock_path(cfg, job))
        got = probe.acquire()
        if got:
            probe.release()
        held.append(not got)
        return real(job, text)
    monkeypatch.setattr(w.store, "note", note)
    assert w.reclaim_scratch() is True
    assert held == [True]                   # a retry of B cannot start between the delete and the note


def test_assemble_command_can_name_the_job(tmp):
    """`{job}` in commands.assemble: a wrapper such as resman can name each lane's assembly."""
    raw = base_config(tmp)
    raw["commands"]["assemble"] = raw["commands"]["assemble"] + ["--label", "lane-{job}"]
    cfg = config_from_dict(raw)
    assert worker(cfg, A).run() == 0
    assert state(cfg, A)["status"] == "done"
    assert any(c["tool"] == "bm-graph" and f"lane-{A}" in c["args"] for c in calls(tmp))


def test_plan_shows_an_assemble_command_with_job(tmp, capsys):
    """`pilot plan` prints the first job's assemble command: it must fill in `{job}` too, or a
    config written for resman makes `plan` fail with "unknown placeholder 'job'"."""
    from types import SimpleNamespace
    from pilot_runner.cli import cmd_plan
    raw = base_config(tmp)
    raw["commands"]["assemble"] = raw["commands"]["assemble"] + ["--label", "lane-{job}"]
    cfg = config_from_dict(raw)
    a = SimpleNamespace(only=None, slice=None, limit=None, no_coassembly=False)
    assert cmd_plan(cfg, a) == 0
    first = select_jobs(build_jobs(cfg), cfg)[0].name
    assert f"lane-{first}" in capsys.readouterr().out
