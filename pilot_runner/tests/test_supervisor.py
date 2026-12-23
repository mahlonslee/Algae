"""The supervisor: one queue, lanes and download slots, real worker processes on stand-in tools."""
import json
import os
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from conftest import base_config, calls, write_shortlist, write_toml
from pilot_runner import supervisor as sup_mod
from pilot_runner.config import load_config
from pilot_runner.jobs import build_jobs, select_jobs
from pilot_runner.runner import Runner, active_workers
from pilot_runner.state import STAGES, StateStore
from pilot_runner.supervisor import Supervisor
from pilot_runner.system import RunnerLock

SRC = str(Path(__file__).resolve().parents[1] / "src")
NAMES = [f"SRR000001{i}" for i in range(6)]


def setup(tmp, n=6, sleep="", fail="", **over):
    raw = base_config(tmp)
    write_shortlist(Path(raw["paths"]["shortlist"]),
                    [(i + 1, NAMES[i], "A_coverage_ready", 4.0, "PAIRED") for i in range(n)])
    raw["env"]["FAKE_SLEEP"] = sleep
    raw["env"]["FAKE_FAIL"] = fail
    for key, val in over.items():
        sec, _, name = key.partition("__")
        if name:
            raw.setdefault(sec, {})[name] = val
        else:
            raw[sec] = val
    path = tmp / "pilot.toml"
    write_toml(path, raw)
    return load_config(path), raw


class Watched(Supervisor):
    """Notes what was running after every look."""

    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        self.looks = []

    def tick(self):
        more = super().tick()
        self.looks.append({n: w["role"] for n, w in self.memo["workers"].items()})
        return more


def make(cfg, cls=Watched, only=None, **kw):
    jobs = build_jobs(cfg)
    kw = {"lanes": 2, "fetch_slots": 1, "fetch_ahead": 2, "poll_s": 0.05, "cooldown_s": 0.2,
          "start_grace_s": 0, **kw}
    return cls(cfg, select_jobs(jobs, cfg, only=only), jobs, **kw)


def state(cfg, job):
    return StateStore(cfg.state_dir).load(job)


def count(tmp, tool):
    return sum(1 for c in calls(tmp) if c["tool"] == tool)


def wait_for(pred, timeout=40):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if pred():
            return True
        time.sleep(0.05)
    return False


def only_lane_workers_left(cfg, n=2):
    """The supervisor's own list holds just `n` lane workers, and each holds its job lock.

    A test that is about to act on "the workers" from outside (kill the supervisor, `stop --now`)
    waits for this first. A worker is listed from the moment it is started, but takes its lock only
    once its Python is up, which can take seconds on a loaded PC; and a download worker comes and
    goes. Until both have settled, "the locks held now" is not "the workers that exist"."""
    try:
        workers = json.loads((cfg.data / "supervisor" / "supervisor.json").read_text(encoding="utf-8"))["workers"]
    except (OSError, ValueError, KeyError):
        return False                # not written yet, or being replaced: look again
    return len(workers) == n and all(w.get("role") == "lane" for w in workers.values()) \
        and set(workers) <= set(active_workers(cfg))


def cli(tmp, *args):
    env = dict(os.environ, PYTHONPATH=SRC + os.pathsep + os.environ.get("PYTHONPATH", ""))
    return subprocess.Popen([sys.executable, "-m", "pilot_runner.supervisor", *args,
                             "--config", str(tmp / "pilot.toml")], env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)


def all_done_once(cfg, names, tmp):
    for name in names:
        st = state(cfg, name)
        assert st["status"] == "done", (name, st.get("error"))
        assert [st["stages"][s]["attempts"] for s in STAGES] == [1] * len(STAGES), name
        assert (cfg.results_dir / name / "bins" / "kept_bins").is_dir()
        assert not (cfg.work / name).exists()
    assert count(tmp, "bm-graph") == len(names)         # nothing was assembled twice


# --------------------------------------------------------------------------- the normal run

def test_two_lanes_and_downloads_ahead(tmp):
    cfg, _ = setup(tmp, sleep="bm-graph:1")
    s = make(cfg)
    assert s.run() == 0
    all_done_once(cfg, NAMES, tmp)
    lanes = [sum(1 for r in look.values() if r == "lane") for look in s.looks]
    assert max(lanes) == 2                                          # never more, and both were used
    assert any("fetch" in look.values() for look in s.looks)       # reads were downloaded ahead
    assert max(sum(1 for r in look.values() if r == "fetch") for look in s.looks) == 1
    assert (cfg.data / "pilot_summary.tsv").is_file()
    assert (cfg.data / "report" / "pilot_report.html").is_file()
    status = json.loads((cfg.data / "supervisor" / "status.json").read_text())
    assert status["counts"] == {"done": 6} and status["running"] == []
    assert active_workers(cfg) == []
    assert make(cfg).run() == 0                                     # a second go finds nothing to do
    assert count(tmp, "bm-graph") == 6


def test_same_results_as_the_plain_runner(tmp):
    (tmp / "a").mkdir()
    (tmp / "b").mkdir()
    cfg_a, _ = setup(tmp / "a", n=3)
    cfg_b, _ = setup(tmp / "b", n=3)
    assert make(cfg_a).run() == 0
    jobs = build_jobs(cfg_b)
    assert Runner(cfg_b, jobs, all_jobs=jobs).run() == 0

    def tree(cfg):
        root = cfg.results_dir
        return sorted(str(p.relative_to(root)) for p in root.rglob("*") if p.is_file())
    assert tree(cfg_a) == tree(cfg_b)
    for name in NAMES[:3]:
        fa, fb = state(cfg_a, name)["stages"], state(cfg_b, name)["stages"]
        for s in ("bin", "qc", "place"):
            strip = lambda f: {k: v for k, v in f.items() if k not in ("seconds", "peak_ram_gb")}  # noqa: E731
            assert strip(fa[s]["facts"]) == strip(fb[s]["facts"]), (name, s)


def test_one_lane_no_downloads_ahead(tmp):
    cfg, _ = setup(tmp, n=3)
    s = make(cfg, lanes=1, fetch_slots=0)
    assert s.run() == 0
    all_done_once(cfg, NAMES[:3], tmp)
    assert all(len(look) <= 1 and "fetch" not in look.values() for look in s.looks)


def test_no_room_means_no_download_ahead(tmp, monkeypatch):
    cfg, _ = setup(tmp, n=4, sleep="bm-graph:0.5")
    monkeypatch.setattr(sup_mod, "free_gb", lambda path: 0.0)
    s = make(cfg)
    assert s.run() == 0
    all_done_once(cfg, NAMES[:4], tmp)
    assert not any("fetch" in look.values() for look in s.looks)


def test_coassembly_runs_with_no_other_lane(tmp):
    cfg, _ = setup(tmp, n=3, sleep="bm-graph:0.5",
                   coassembly=[{"name": "pond", "runs": [NAMES[0], NAMES[1]]}])
    s = make(cfg)
    assert s.run() == 0
    assert state(cfg, "co_pond")["status"] == "done"
    with_co = [look for look in s.looks if look.get("co_pond") == "lane"]
    assert with_co
    assert all(sum(1 for r in look.values() if r == "lane") == 1 for look in with_co)


# --------------------------------------------------------------------------- stops and crashes

def test_supervisor_killed_workers_carry_on_and_a_new_one_takes_over(tmp):
    cfg, _ = setup(tmp, sleep="bm-graph:8")
    p = cli(tmp, "run", "--unmanaged", "--poll", "0.1", "--fetch-ahead", "2")
    assert wait_for(lambda: count(tmp, "bm-graph") >= 2), p.stdout.read() if p.poll() is not None else ""
    # the downloads ahead are over and both lane workers hold their locks: no worker is still on
    # its way to a lock when the supervisor is killed (it would turn up after the checks below)
    assert wait_for(lambda: only_lane_workers_left(cfg)), p.stdout.read() if p.poll() is not None else ""
    running = [n for n in active_workers(cfg) if state(cfg, n)["stages"]["assemble"]["status"] == "running"]
    assert len(running) == 2
    if os.name == "nt":
        subprocess.run(["taskkill", "/F", "/PID", str(p.pid)], capture_output=True)   # not /T: only itself
    else:
        os.kill(p.pid, signal.SIGKILL)
    p.wait(timeout=30)
    # with no supervisor, the two lanes finish their jobs, and nothing new is started
    assert wait_for(lambda: all(state(cfg, n)["status"] == "done" for n in running)), \
        [state(cfg, n) for n in running]
    assert wait_for(lambda: active_workers(cfg) == [])
    assert sum(1 for n in NAMES if state(cfg, n)["status"] == "done") == 2
    p2 = cli(tmp, "run", "--unmanaged", "--poll", "0.1", "--fetch-ahead", "2")
    out, _ = p2.communicate(timeout=180)
    assert p2.returncode == 0, out
    all_done_once(cfg, NAMES, tmp)


def test_new_supervisor_fills_only_free_slots(tmp):
    cfg, _ = setup(tmp, n=4, sleep="bm-graph:3")
    first = make(cfg)
    first.dir.mkdir(parents=True, exist_ok=True)
    assert first.tick()                                 # two lanes and a download start
    lanes = {n for n, w in first.memo["workers"].items() if w["role"] == "lane"}
    assert len(lanes) == 2
    # both lane workers hold their locks (two locks of any kind would not do: one could be the
    # download worker's). The download worker may still be on its way to its lock, which is
    # what the start grace is for, so the new supervisor gets one as in real use.
    assert wait_for(lambda: lanes <= set(active_workers(cfg)))
    second = make(cfg, start_grace_s=5)                 # as after a supervisor crash: it has no children
    second._load_memo()
    assert second.tick()
    assert second.children == {}                        # both lanes are taken: nothing more is started
    assert sum(1 for look in second.looks[-1].values() if look == "lane") == 2
    while second.tick():
        time.sleep(0.05)
        for p in first.children.values():               # reap, as the dead supervisor's parent would
            p.poll()
    all_done_once(cfg, NAMES[:4], tmp)


def test_killed_worker_is_started_once_more_then_held(tmp):
    cfg, raw = setup(tmp, n=1, sleep="bm-graph:20")
    s = make(cfg, cls=Supervisor)
    s.dir.mkdir(parents=True, exist_ok=True)

    def kill_at_assembly(n):
        assert wait_for(lambda: count(tmp, "bm-graph") == n)
        p = s.children[NAMES[0]]
        p.kill()                                        # like the worker crashing; its step stays "running"
        p.wait(timeout=30)
    assert s.tick()
    kill_at_assembly(1)
    assert s.tick()                                     # sees it gone
    assert s.memo["crashes"] == {NAMES[0]: 1} and not s.memo["held"]
    assert wait_for(lambda: s.tick() and NAMES[0] in s.children, timeout=15)    # started once more
    kill_at_assembly(2)
    assert s.tick() is False                            # held back: nothing left to start
    assert NAMES[0] in s.memo["held"]
    assert make(cfg).run() == 0                         # a fresh supervisor leaves a held job alone
    assert count(tmp, "bm-graph") == 2
    raw["env"]["FAKE_SLEEP"] = ""
    write_toml(tmp / "pilot.toml", raw)
    cfg = load_config(tmp / "pilot.toml")
    assert make(cfg, retry_failed=True).run() == 0      # --retry-failed lets it go again
    st = state(cfg, NAMES[0])
    assert st["status"] == "done"
    assert st["stages"]["fetch"]["attempts"] == 1 and st["stages"]["assemble"]["attempts"] == 3


def test_restart_does_not_count_against_a_job(tmp):
    """Workers that died with the last supervisor (a reboot) are started again without a strike."""
    cfg, _ = setup(tmp, n=1, sleep="bm-graph:20")
    first = make(cfg, cls=Supervisor)
    first.dir.mkdir(parents=True, exist_ok=True)
    assert first.tick()
    assert wait_for(lambda: count(tmp, "bm-graph") == 1)
    first.children[NAMES[0]].kill()
    first.children[NAMES[0]].wait(timeout=30)
    for _ in range(3):                                  # three "reboots" in a row
        s = make(cfg, cls=Supervisor)
        s._load_memo()
        assert s.tick()
        assert s.memo["crashes"] == {} and s.memo["held"] == {}
        assert NAMES[0] in s.children                   # started again at once
        n = count(tmp, "bm-graph")
        assert wait_for(lambda: count(tmp, "bm-graph") == n + 1)
        s.children[NAMES[0]].kill()
        s.children[NAMES[0]].wait(timeout=30)


def test_stop_file(tmp):
    # a long assembly: both lanes are still assembling when STOP is dropped, even if one worker
    # took seconds longer to start than the other
    cfg, _ = setup(tmp, sleep="bm-graph:10")

    def drop_stop():
        wait_for(lambda: count(tmp, "bm-graph") >= 2)
        cfg.stop_file.write_text("")
    threading.Thread(target=drop_stop, daemon=True).start()
    assert make(cfg).run() == 0
    assert cfg.stop_file.exists()
    assert active_workers(cfg) == []
    states = [state(cfg, n) for n in NAMES]
    assert not any(st["stages"][s]["status"] == "running" for st in states for s in STAGES)
    assert sum(1 for st in states if st["stages"]["assemble"]["status"] == "done") == 2
    assert not any(st["status"] == "done" for st in states)     # each stopped after its current step
    assert make(cfg).run() == 0                                 # clears STOP and carries on
    assert not cfg.stop_file.exists()
    all_done_once(cfg, NAMES, tmp)


def test_stop_now_ends_the_workers(tmp):
    cfg, _ = setup(tmp, n=3, sleep="bm-graph:30")
    p = cli(tmp, "run", "--unmanaged", "--poll", "0.1")
    assert wait_for(lambda: count(tmp, "bm-graph") >= 2), p.stdout.read() if p.poll() is not None else ""
    # the third job's download worker has come and gone: `stop --now` ends the workers that hold
    # a lock when it looks, so one still on its way to its lock would be reported "still running"
    assert wait_for(lambda: only_lane_workers_left(cfg)), p.stdout.read() if p.poll() is not None else ""
    st = cli(tmp, "status")
    out, _ = st.communicate(timeout=60)
    assert "supervisor: running" in out and out.count("\tlane\tassemble\t") == 2, out
    stop = cli(tmp, "stop", "--now")
    out, _ = stop.communicate(timeout=60)
    assert stop.returncode == 0, out
    assert p.wait(timeout=60) == 0
    assert wait_for(lambda: active_workers(cfg) == [])
    assert cfg.stop_file.exists()


def test_stop_now_also_ends_a_worker_that_has_no_lock_yet(tmp):
    """A worker the supervisor has started but whose Python is not up yet holds no lock. `stop --now`
    ends it too, going by the supervisor's list, and does not report it as still running."""
    cfg, _ = setup(tmp, n=1)
    (cfg.data / "supervisor").mkdir(parents=True)
    slow = str(Path(__file__).resolve().parent / "slow_start")
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([SRC, slow, os.environ.get("PYTHONPATH", "")]),
               PILOT_TEST_WORKER_DELAY="120")
    p = subprocess.Popen([sys.executable, "-m", "pilot_runner", "run", "--config", str(tmp / "pilot.toml"),
                          "--worker", "--only", NAMES[0]], env=env,
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                         **({"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP} if os.name == "nt"
                            else {"start_new_session": True}))
    try:
        assert wait_for(lambda: sup_mod.is_worker_process(p.pid, NAMES[0]), 120)
        assert active_workers(cfg) == []                    # it is there, and holds no lock
        (cfg.data / "supervisor" / "supervisor.json").write_text(json.dumps(
            {"workers": {NAMES[0]: {"role": "lane", "pid": p.pid, "started": "", "retry": False}}}))
        stop = cli(tmp, "stop", "--now")
        out, _ = stop.communicate(timeout=120)
        assert stop.returncode == 0 and "still starting" in out and "still running" not in out, out
        p.wait(timeout=30)                                  # ended, not left to wake up later
    finally:
        if p.poll() is None:
            p.kill()
            p.wait()
    assert count(tmp, "prefetch") == 0 and active_workers(cfg) == []


def test_a_worker_that_starts_after_stop_does_no_step(tmp):
    """What makes a late worker harmless: it takes its lock, finds STOP, and ends at once."""
    cfg, _ = setup(tmp, n=1)
    cfg.data.mkdir(parents=True)
    cfg.stop_file.write_text("")
    jobs = build_jobs(cfg)
    assert Runner(cfg, select_jobs(jobs, cfg, only=[NAMES[0]]), all_jobs=jobs, worker=True).run() == 0
    assert count(tmp, "prefetch") == 0 and state(cfg, NAMES[0])["status"] == "pending"
    assert cfg.stop_file.exists() and active_workers(cfg) == []


def test_repeated_failures_at_one_step_stop_the_batch(tmp):
    cfg, _ = setup(tmp, fail="bm-graph:3")
    assert make(cfg, lanes=1).run() == 4
    assert count(tmp, "bm-graph") == 3
    assert sum(1 for n in NAMES if state(cfg, n)["status"] == "failed") == 3
    assert make(cfg, lanes=1).run() == 4                    # stays stopped until told otherwise
    assert count(tmp, "bm-graph") == 3
    assert make(cfg, lanes=1, retry_failed=True).run() == 0
    for n in NAMES:
        assert state(cfg, n)["status"] == "done"
    assert count(tmp, "bm-graph") == 9


def test_failed_job_is_left_until_retry(tmp):
    cfg, _ = setup(tmp, n=3, fail="bm-graph:1")
    assert make(cfg, lanes=1).run() == 0
    assert [state(cfg, n)["status"] for n in NAMES[:3]] == ["failed", "done", "done"]
    assert make(cfg, lanes=1).run() == 0
    assert state(cfg, NAMES[0])["status"] == "failed"
    assert make(cfg, lanes=1, retry_failed=True).run() == 0
    assert state(cfg, NAMES[0])["status"] == "done"
    assert state(cfg, NAMES[0])["stages"]["fetch"]["attempts"] == 2      # reads were freed at the failure


# --------------------------------------------------------------------------- locks and arguments

def test_refused_beside_another_supervisor_or_a_plain_runner(tmp):
    cfg, _ = setup(tmp, n=1)
    cfg.data.mkdir(parents=True)
    for name in ("supervisor.lock", "runner.lock"):
        held = RunnerLock(cfg.data / name)
        assert held.acquire()
        try:
            assert make(cfg).run() == 3
        finally:
            held.release()
    assert count(tmp, "prefetch") == 0


def test_two_lanes_need_resman(tmp):
    cfg, raw = setup(tmp, n=1)
    p = cli(tmp, "run")
    out, _ = p.communicate(timeout=60)
    assert p.returncode == 2 and "resman" in out
    assert count(tmp, "prefetch") == 0
    p = cli(tmp, "run", "--lanes", "1")
    out, _ = p.communicate(timeout=120)
    assert p.returncode == 0, out
    assert state(cfg, NAMES[0])["status"] == "done"
    assert (cfg.logs_dir / "supervisor.log").is_file()


# --------------------------------------------------------------------------- taking over two plain copies

def test_adopt_moves_a_plain_runners_jobs(tmp):
    (tmp / "lane2").mkdir()
    cfg, _ = setup(tmp, n=3)
    lane, _ = setup(tmp / "lane2", n=3)
    jobs = build_jobs(lane)
    assert Runner(lane, select_jobs(jobs, lane, only=[NAMES[0]]), all_jobs=jobs).run() == 0      # finished there
    assert Runner(lane, select_jobs(jobs, lane, only=[NAMES[1]]), all_jobs=jobs, worker=True,
                  until="fetch").run() == 0                                                      # reads down there
    assert make(cfg, only=[NAMES[2]]).run() == 0                                                 # finished here
    p = cli(tmp, "adopt", "--from", str(lane.data), "--from-work", str(lane.work))
    out, _ = p.communicate(timeout=60)
    assert p.returncode == 0, out
    assert "2 job(s) moved" in out
    assert state(cfg, NAMES[0])["status"] == "done"
    assert (cfg.results_dir / NAMES[0] / "bins" / "kept_bins").is_dir()
    assert not (lane.results_dir / NAMES[0]).exists() and not (lane.state_dir / f"{NAMES[0]}.json").exists()
    assert (cfg.work / NAMES[1] / "fetch" / f"{NAMES[1]}_1.fastq").is_file()
    before = count(tmp, "prefetch") + count(tmp / "lane2", "prefetch")
    assert make(cfg).run() == 0
    assert state(cfg, NAMES[1])["status"] == "done"
    assert state(cfg, NAMES[1])["stages"]["fetch"]["attempts"] == 1          # its reads were not fetched again
    assert count(tmp, "prefetch") + count(tmp / "lane2", "prefetch") == before


def test_adopt_never_overwrites(tmp):
    (tmp / "lane2").mkdir()
    cfg, _ = setup(tmp, n=2)
    lane, _ = setup(tmp / "lane2", n=2)
    jobs = build_jobs(lane)
    assert Runner(lane, select_jobs(jobs, lane, only=[NAMES[0]]), all_jobs=jobs).run() == 0
    assert make(cfg, only=[NAMES[0]]).run() == 0                # the same job was also run here
    p = cli(tmp, "adopt", "--from", str(lane.data))
    out, _ = p.communicate(timeout=60)
    assert p.returncode == 1, out
    assert "NOT moved" in out
    assert (lane.results_dir / NAMES[0]).is_dir() and (lane.state_dir / f"{NAMES[0]}.json").is_file()
    held = RunnerLock(lane.data / "runner.lock")                # the other runner still working
    assert held.acquire()
    try:
        p = cli(tmp, "adopt", "--from", str(lane.data))
        out, _ = p.communicate(timeout=60)
        assert p.returncode == 3, out
    finally:
        held.release()


# --------------------------------------------------------------------------- files busy for a moment (Windows)

def test_state_file_being_replaced_is_read_again(tmp, monkeypatch):
    """On Windows, reading a state file in the instant a worker replaces it is refused."""
    cfg, _ = setup(tmp, n=1)
    store = StateStore(cfg.state_dir)
    store.update(NAMES[0], lambda st: st.update(status="failed", error="bin: x"))
    real = Path.read_text
    refusals = {"left": 3}

    def read_text(self, *a, **kw):
        if self.name == f"{NAMES[0]}.json" and refusals["left"]:
            refusals["left"] -= 1
            raise PermissionError(13, "Permission denied", str(self))
        return real(self, *a, **kw)
    monkeypatch.setattr(Path, "read_text", read_text)
    assert store.load(NAMES[0])["status"] == "failed"
    assert refusals["left"] == 0
    assert list(cfg.state_dir.glob("*.corrupt-*")) == []        # never mistaken for a damaged file


def test_a_look_that_fails_does_not_end_the_supervisor(tmp, monkeypatch):
    cfg, _ = setup(tmp, n=2)
    s = make(cfg, cls=Supervisor)
    real = s.tick
    n = {"calls": 0}

    def tick():
        n["calls"] += 1
        if n["calls"] in (2, 3):
            raise PermissionError(13, "Permission denied", "state file")
        return real()
    monkeypatch.setattr(s, "tick", tick)
    assert s.run() == 0
    all_done_once(cfg, NAMES[:2], tmp)


# --------------------------------------------------------------------------- from the independent review

def test_plain_runner_and_reset_refuse_while_a_supervisor_runs(tmp):
    """Between two workers a supervisor holds no job lock; its own lock must keep the others out."""
    cfg, _ = setup(tmp, n=1)
    cfg.data.mkdir(parents=True)
    held = RunnerLock(cfg.data / "supervisor.lock")
    assert held.acquire()
    try:
        jobs = build_jobs(cfg)
        assert Runner(cfg, jobs, all_jobs=jobs).run() == 3
        env = dict(os.environ, PYTHONPATH=SRC)
        out = subprocess.run([sys.executable, "-m", "pilot_runner", "reset", "--config", str(tmp / "pilot.toml"),
                              NAMES[0]], env=env, capture_output=True, text=True)
        assert out.returncode == 3 and "supervisor" in out.stderr
    finally:
        held.release()
    assert count(tmp, "prefetch") == 0


def test_a_refused_worker_is_not_a_strike_and_keeps_its_retry(tmp):
    cfg, _ = setup(tmp, n=2)
    s = make(cfg, cls=Supervisor)
    s.dir.mkdir(parents=True, exist_ok=True)
    StateStore(cfg.state_dir).update(NAMES[0], lambda st: st.update(status="failed", error="bin: x"))
    s.memo["workers"][NAMES[0]] = {"role": "lane", "pid": 1, "started": "", "retry": True}
    s._ended(NAMES[0], "lane", 3)                   # exit code 3: a lock was held, it never began
    assert NAMES[0] in s.retry
    s.memo["workers"][NAMES[1]] = {"role": "lane", "pid": 1, "started": "", "retry": False}
    s._ended(NAMES[1], "lane", 3)
    assert s.memo["crashes"] == {} and s.memo["held"] == {} and s.memo["streak"] == ["", 0]
    assert NAMES[1] in s.not_before                 # tried again later, not at once


def test_jobs_sharing_a_run_never_work_at_the_same_time(tmp):
    cfg, _ = setup(tmp, n=3, sleep="prefetch:0.5",
                   coassembly=[{"name": "pond", "runs": [NAMES[2], NAMES[1]]}])
    s = make(cfg, lanes=1, fetch_slots=2, fetch_ahead=3)
    assert s.run() == 0
    assert state(cfg, "co_pond")["status"] == "done"
    for look in s.looks:
        if "co_pond" in look:
            assert NAMES[1] not in look and NAMES[2] not in look, look
    assert any("fetch" in look.values() for look in s.looks)


def test_worker_started_moments_before_a_restart_still_counts(tmp):
    cfg, _ = setup(tmp, n=2)
    s = make(cfg, cls=Supervisor, lanes=1, fetch_slots=0, start_grace_s=30)
    s.dir.mkdir(parents=True, exist_ok=True)
    from pilot_runner.state import now
    s.memo["workers"][NAMES[0]] = {"role": "lane", "pid": 1, "started": now()}    # no lock yet, not our child
    assert s.tick()
    assert s.children == {}                         # the lane is taken: nothing else is started
    s.memo["workers"][NAMES[0]]["started"] = "2026-01-01T00:00:00+00:00"          # long ago: it is gone
    assert s.tick()
    assert list(s.children) == [NAMES[0]]
    s.children[NAMES[0]].wait(timeout=60)


def test_resman_check_wants_the_wrapper_itself(tmp):
    from pilot_runner.supervisor import goes_through_resman
    cfg, raw = setup(tmp, n=1)
    assert not goes_through_resman(cfg)
    raw["commands"]["assemble"] = ["{python}", "tool.py", "--out", "D:/resman/out", "--pairs", "{pairs}"]
    write_toml(tmp / "pilot.toml", raw)
    assert not goes_through_resman(load_config(tmp / "pilot.toml"))       # the word in a path is not enough
    raw["commands"]["assemble"] = ["python", "C:\\x\\resman.py", "run", "--ram", "46", "--", "bm-graph"]
    write_toml(tmp / "pilot.toml", raw)
    assert goes_through_resman(load_config(tmp / "pilot.toml"))
    raw["commands"]["assemble_single"] = ["bm-graph", "--single", "{singles}"]
    write_toml(tmp / "pilot.toml", raw)
    assert not goes_through_resman(load_config(tmp / "pilot.toml"))       # every assembly path counts


def test_stop_now_ends_only_a_process_it_can_identify(tmp):
    from pilot_runner.supervisor import is_worker_process
    assert not is_worker_process(os.getpid(), NAMES[0])         # this test process is not a worker
    assert not is_worker_process(2 ** 22 + 12345, NAMES[0])     # no such process


def test_adopt_refuses_a_source_with_a_worker_and_blocks_until_finished(tmp):
    (tmp / "lane2").mkdir()
    cfg, _ = setup(tmp, n=2)
    lane, _ = setup(tmp / "lane2", n=2)
    jobs = build_jobs(lane)
    assert Runner(lane, select_jobs(jobs, lane, only=[NAMES[0]]), all_jobs=jobs).run() == 0
    from pilot_runner.runner import adopt_marker, worker_lock_path
    busy = RunnerLock(worker_lock_path(lane, NAMES[1]))          # a worker still on the source folder
    assert busy.acquire()
    try:
        p = cli(tmp, "adopt", "--from", str(lane.data))
        out, _ = p.communicate(timeout=60)
        assert p.returncode == 3, out
    finally:
        busy.release()
    assert (lane.results_dir / NAMES[0]).is_dir()                # nothing was moved
    adopt_marker(cfg).parent.mkdir(parents=True, exist_ok=True)
    adopt_marker(cfg).write_text("x")                            # as if an adopt had been cut off
    assert make(cfg).run() == 3                                  # nothing starts on a half-moved folder
    jobs = build_jobs(cfg)
    assert Runner(cfg, jobs, all_jobs=jobs).run() == 3
    assert count(tmp, "prefetch") == 0
    p = cli(tmp, "adopt", "--from", str(lane.data))              # running it again finishes it
    out, _ = p.communicate(timeout=60)
    assert p.returncode == 0, out
    assert not adopt_marker(cfg).exists()
    assert state(cfg, NAMES[0])["status"] == "done"
    assert make(cfg).run() == 0


def test_adopt_refuses_scratch_already_here(tmp):
    (tmp / "lane2").mkdir()
    cfg, _ = setup(tmp, n=1)
    lane, _ = setup(tmp / "lane2", n=1)
    jobs = build_jobs(lane)
    assert Runner(lane, jobs, all_jobs=jobs, worker=True, until="fetch").run() == 0
    (cfg.work / NAMES[0] / "fetch").mkdir(parents=True)          # other reads under the same name
    p = cli(tmp, "adopt", "--from", str(lane.data))
    out, _ = p.communicate(timeout=60)
    assert p.returncode == 1 and "NOT moved" in out, out
    assert (lane.state_dir / f"{NAMES[0]}.json").is_file()


# --------------------------------------------------------------------------- lane 10 review fixes

def test_stop_now_names_the_job_exactly(tmp):
    """A pid from supervisor.json is only ended if its command line is a worker for that very
    job: SRR00000101's worker is not SRR0000010's."""
    p = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)", "pilot_runner", "run",
                          "--worker", "--only", "SRR00000101"])
    try:
        # is_worker_process reads the command line as the platform gives it (/proc on Linux,
        # CIM on Windows, which can take a while on a loaded PC)
        assert wait_for(lambda: sup_mod.is_worker_process(p.pid, "SRR00000101"), 120)
        assert not sup_mod.is_worker_process(p.pid, "SRR0000010")
    finally:
        p.kill()
        p.wait()


def test_windows_workers_get_a_console_of_their_own(tmp, monkeypatch):
    """On Windows a worker must not share the supervisor's console: closing that window would
    end it (CTRL_CLOSE_EVENT reaches every process on the console, whatever its group)."""
    cfg, _ = setup(tmp, n=1)
    s = make(cfg)
    seen = []

    class FakePopen:
        pid = 4242

        def __init__(self, cmd, **kw):
            seen.append(kw.get("creationflags", 0))

    monkeypatch.setattr(sup_mod, "IS_WINDOWS", True)
    for name, val in (("CREATE_NEW_PROCESS_GROUP", 0x200), ("CREATE_NO_WINDOW", 0x08000000),
                      ("CREATE_BREAKAWAY_FROM_JOB", 0x01000000)):
        monkeypatch.setattr(subprocess, name, val, raising=False)
    monkeypatch.setattr(sup_mod.subprocess, "Popen", FakePopen)
    s._spawn(build_jobs(cfg)[0], "lane")
    assert seen and seen[0] & 0x08000000 and seen[0] & 0x200


# --------------------------------------------------------------------------- no lock is not "gone"

def _lockless_worker(cfg, name):
    """A live process whose command line is a worker's for `name`, holding no lock: a worker
    that has not reached its lock yet on a loaded PC."""
    return subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)", "pilot_runner", "run",
                             "--worker", "--only", name])


def test_a_live_worker_without_its_lock_keeps_its_lane(tmp):
    """After a restart, a worker from the memo that holds no lock but whose process is there is
    still counted, however long ago it was started: no third job is started beside it."""
    cfg, _ = setup(tmp, n=3)
    p = _lockless_worker(cfg, NAMES[0])
    try:
        assert wait_for(lambda: sup_mod.is_worker_process(p.pid, NAMES[0]), 120)
        s = make(cfg, cls=Supervisor, lanes=1, fetch_slots=0)       # start_grace_s is 0 here
        s.dir.mkdir(parents=True, exist_ok=True)
        s.memo["workers"][NAMES[0]] = {"role": "lane", "pid": p.pid, "started": "2026-01-01T00:00:00+00:00"}
        for _ in range(3):
            assert s.tick()
            assert s.children == {} and NAMES[0] in s.memo["workers"]
    finally:
        p.kill()
        p.wait()
    assert s.tick()                                 # its process is gone for certain: the lane is free
    assert len(s.children) == 1
    assert s.memo["crashes"] == {}                  # never seen running by this supervisor: no strike
    for c in s.children.values():
        c.wait(timeout=60)


def test_an_unknown_answer_never_frees_a_lane(tmp, monkeypatch):
    """If the process lookup fails or times out (PowerShell on a loaded PC), the worker counts
    as still there. Only a certain "not that worker" gives its lane away."""
    cfg, _ = setup(tmp, n=3)
    s = make(cfg, cls=Supervisor, lanes=1, fetch_slots=0)
    s.dir.mkdir(parents=True, exist_ok=True)
    s.memo["workers"][NAMES[0]] = {"role": "lane", "pid": 4242, "started": "2026-01-01T00:00:00+00:00"}
    answers = []
    monkeypatch.setattr(sup_mod, "worker_process_state", lambda pid, name: answers.append((pid, name)) or None)
    assert s.tick() and s.tick()
    assert s.children == {} and answers == [(4242, NAMES[0])] * 2
    monkeypatch.setattr(sup_mod, "worker_process_state", lambda pid, name: False)
    assert s.tick()
    assert len(s.children) == 1
    for c in s.children.values():
        c.wait(timeout=60)


def test_process_lookup_tells_unknown_from_no(monkeypatch):
    assert sup_mod.worker_process_state(os.getpid(), NAMES[0]) is False     # alive, not a worker
    dead = subprocess.Popen([sys.executable, "-c", "pass"])
    dead.wait()
    assert sup_mod.worker_process_state(dead.pid, NAMES[0]) is False        # gone for certain
    monkeypatch.setattr(sup_mod, "_pid_alive", lambda pid: None)

    def boom(*a, **kw):
        raise subprocess.TimeoutExpired("powershell", 60)
    monkeypatch.setattr(sup_mod.subprocess, "run", boom)
    monkeypatch.setattr(sup_mod, "IS_WINDOWS", True)
    assert sup_mod.worker_process_state(os.getpid(), NAMES[0]) is None      # the lookup timed out
    assert sup_mod.is_worker_process(os.getpid(), NAMES[0]) is False        # stop --now ends nothing on it
