"""The supervisor: one queue, several workers.

  python -m pilot_runner.supervisor run    --config pilot.toml [--lanes 2]   work through the list
  python -m pilot_runner.supervisor status --config pilot.toml               what is running and waiting
  python -m pilot_runner.supervisor stop   --config pilot.toml [--now]       stop after the current steps (or now)
  python -m pilot_runner.supervisor adopt  --config pilot.toml --from DIR    take over a plain runner's data folder

It starts the runner once per job (`python -m pilot_runner run --worker --only JOB`) and decides
only which job goes next and how many run at once:

* lanes: each lane takes one job from assembly (or from the download, if its reads are not
  down yet) to the archive. Co-assemblies run with no other lane busy.
* download slots: a worker with `--until fetch` downloads the reads of a job further down the
  list while the lanes are busy, as the plain runner's download-ahead does.

It keeps no record of its own of what is done: that is each job's state file, written by the
runner. What is running is whatever holds a job lock, which the operating system drops when a
worker ends for any reason. So the supervisor can be killed and started again at any moment:
workers carry on without it (they are started in their own process group), and a new
supervisor finds them by their locks and fills only the free slots. Its own small file
(<data>/supervisor/supervisor.json) holds what cannot be read back from the jobs: which role
each worker was started in, jobs held back after repeated crashes, and the run of failures
at one step that stops the batch.
"""

from __future__ import annotations

import argparse
import datetime
import json
import logging
import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

from .config import Config, ConfigError, load_config
from .jobs import Job, build_jobs, select_jobs
from .remote_qc import result_ready
from .report import write_summary
from .runner import acquire_batch_lock, active_workers, adopt_marker
from .stages import fetch_estimate_gb
from .state import STAGES, TERMINAL, StateStore, now
from .system import RunnerLock, atomic_write_json, free_gb

log = logging.getLogger("pilot_runner.supervisor")

IS_WINDOWS = os.name == "nt"
SRC = str(Path(__file__).resolve().parents[1])     # the folder that holds the pilot_runner package


class Supervisor:
    def __init__(self, cfg: Config, jobs: list[Job], all_jobs: list[Job] | None = None, *,
                 lanes: int = 2, fetch_slots: int = 1, fetch_ahead: int | None = None,
                 retry_failed: bool = False, poll_s: float = 5.0, cooldown_s: float = 60.0,
                 max_crashes: int = 2, start_grace_s: float = 15.0):
        if lanes < 1 or fetch_slots < 0:
            raise ValueError("lanes must be 1 or more and fetch_slots 0 or more")
        if cfg.source is None:
            raise ValueError("the supervisor needs a config file on disk to hand to its workers")
        self.cfg = cfg
        self.jobs = jobs
        self.all_jobs = all_jobs or jobs
        self.lanes = lanes
        self.fetch_slots = fetch_slots
        self.fetch_ahead = int(cfg.run["fetch_ahead"]) if fetch_ahead is None else fetch_ahead
        self.poll_s = poll_s
        self.cooldown_s = cooldown_s            # wait before starting a job again that made no progress
        self.max_crashes = max_crashes          # a job whose worker died this often is held back
        # A worker the last supervisor started moments before it died may not hold its lock yet:
        # for this long after its start it still counts as running.
        self.start_grace_s = start_grace_s
        self.store = StateStore(cfg.state_dir)
        self.dir = cfg.data / "supervisor"
        self.children: dict[str, subprocess.Popen] = {}      # workers this process started
        self.memo = {"workers": {}, "crashes": {}, "held": {}, "streak": ["", 0], "breaker": ""}
        self.retry_failed = retry_failed
        self.retry = {j.name for j in jobs if retry_failed and self.store.load(j.name)["status"] == "failed"}
        self.seen: set[str] = set()             # workers of an earlier supervisor seen holding their lock
        self.not_before: dict[str, float] = {}
        self.stopping = False
        self._last_status = None
        self._slow: set[str] = set()                # workers without a lock whose process is still there
        self._cloud_deadline: float | None = None   # when to stop waiting for cloud QC results

    # ------------------------------------------------------------------ its own small file
    def _load_memo(self) -> None:
        try:
            saved = json.loads((self.dir / "supervisor.json").read_text(encoding="utf-8"))
            for key in self.memo:
                if key in saved and isinstance(saved[key], type(self.memo[key])):
                    self.memo[key] = saved[key]
        except (OSError, ValueError):
            pass        # first start, or an unreadable file: everything in it can be done without

    def _save_memo(self) -> None:
        atomic_write_json(self.dir / "supervisor.json", self.memo)

    # ------------------------------------------------------------------ reading the jobs
    def _reads_ready(self, st: dict, job: Job) -> bool:
        return st["stages"]["fetch"]["status"] == "done" and st["stages"]["assemble"]["status"] != "done" \
            and (self.cfg.work / job.name / "fetch").is_dir()

    def _needs_fetch(self, st: dict, job: Job) -> bool:
        return st["stages"]["assemble"]["status"] != "done" and not self._reads_ready(st, job)

    def _at_cloud(self, st: dict, job: Job) -> bool:
        """Its QC was handed to a cloud session ([qc] remote) and the result is not back yet.

        Nothing can be done for it until then: a worker started for it would find nothing to
        do (or wait for the result while holding a lane), so it is not handed out."""
        return st["status"] not in TERMINAL and st["stages"]["qc"]["status"] == "remote" \
            and not result_ready(self.cfg, job.name)

    def _open(self, st: dict, job: Job) -> bool:
        """Still to be worked on by this run."""
        if job.name in self.memo["held"]:
            return False
        if self._at_cloud(st, job):
            return False
        if st["status"] == "failed":
            return job.name in self.retry
        if st["status"] == "skipped":       # the worker reopens it itself, as the plain runner does
            return st.get("error", "").startswith("single-end") and self.cfg.has_command("assemble_single")
        return st["status"] not in TERMINAL

    # ------------------------------------------------------------------ starting a worker
    def _spawn(self, job: Job, role: str) -> None:
        cmd = [sys.executable, "-m", "pilot_runner", "run", "--worker", "--config",
               str(Path(self.cfg.source).resolve()),
               "--only", job.name]
        if role == "fetch":
            cmd += ["--until", "fetch"]
        retry = job.name in self.retry
        if retry:
            cmd.append("--retry-failed")
            self.retry.discard(job.name)
        env = dict(os.environ)
        env["PYTHONPATH"] = SRC + os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else SRC
        out_dir = self.cfg.logs_dir / job.name
        out_dir.mkdir(parents=True, exist_ok=True)
        with open(out_dir / "worker.out", "ab") as out:
            # Its own process group (session on Linux): Ctrl+C in the supervisor's window does not
            # reach it, and it outlives the supervisor.
            if IS_WINDOWS:
                # CREATE_NO_WINDOW: a console of its own, hidden. A new process group keeps Ctrl+C
                # away, but closing the supervisor's window (or logging off) ends every process
                # attached to that console, whatever its group: the workers would die with it.
                flags = subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW
                try:        # also out of any job object that would end it with the supervisor
                    p = subprocess.Popen(cmd, env=env, stdin=subprocess.DEVNULL, stdout=out, stderr=out,
                                         creationflags=flags | subprocess.CREATE_BREAKAWAY_FROM_JOB)
                except OSError:
                    p = subprocess.Popen(cmd, env=env, stdin=subprocess.DEVNULL, stdout=out, stderr=out,
                                         creationflags=flags)
            else:
                p = subprocess.Popen(cmd, env=env, stdin=subprocess.DEVNULL, stdout=out, stderr=out,
                                     start_new_session=True)
        self.children[job.name] = p
        self.memo["workers"][job.name] = {"role": role, "pid": p.pid, "started": now(), "retry": retry}
        self._save_memo()
        log.info("%s: %s worker started (pid %d)", job.name, "download" if role == "fetch" else "lane", p.pid)

    # ------------------------------------------------------------------ a worker has ended
    def _ended(self, name: str, role: str, returncode: int | None, watched: bool = True) -> None:
        """returncode is None for a worker started by an earlier supervisor (found by its lock).
        watched: this supervisor saw it running. A worker that was gone before this supervisor
        started ended with the last one, in a restart or a power cut, and that is not held
        against the job."""
        st = self.store.load(name)          # first: if the file is busy, this look is simply repeated
        was = self.memo["workers"].pop(name, None) or {}
        self.seen.discard(name)
        fetched = st["stages"]["fetch"]["status"] == "done" or st["stages"]["assemble"]["status"] == "done"
        progressed = st["status"] in TERMINAL or (role == "fetch" and fetched)
        if st["status"] in TERMINAL:
            self.memo["crashes"].pop(name, None)
        if role == "lane" and st["status"] == "done":
            self.memo["streak"] = ["", 0]
            log.info("%s: done", name)
        elif st["status"] == "failed" and returncode == 3 and was.get("retry"):
            self.retry.add(name)        # refused before it began (a lock was held): the retry still stands
            self.not_before[name] = time.monotonic() + self.cooldown_s
        elif st["status"] == "failed":
            step = next((s for s in STAGES if st["stages"][s]["status"] == "failed"), "?")
            n = self.memo["streak"][1] + 1 if self.memo["streak"][0] == step else 1
            self.memo["streak"] = [step, n]
            log.error("%s: FAILED at %s: %s", name, step, st.get("error", ""))
            limit = int(self.cfg.run["stop_after_same_failures"])
            if limit and n >= limit and not self.memo["breaker"]:
                self.memo["breaker"] = f"{limit} jobs in a row failed at {step}"
                log.error("%s: no more jobs will be started; this looks like a setup problem, not bad "
                          "samples. Fix it, then run again with --retry-failed.", self.memo["breaker"])
        elif st["status"] == "skipped":
            log.info("%s: skipped (%s)", name, st.get("error", ""))
        elif not progressed and not self.stopping:
            # A worker that ends by itself never leaves a step marked running; one that was killed does.
            cut_off = any(st["stages"][s]["status"] == "running" for s in STAGES)
            if not watched:
                pass                # start it again at once: its step is simply redone
            elif returncode in (0, 3, 130) or (returncode is None and not cut_off):
                # ended on its own without finishing (a download put off for lack of room, or a
                # lock held by something else, exit code 3): try again, but not at once
                self.not_before[name] = time.monotonic() + self.cooldown_s
            else:
                n = self.memo["crashes"].get(name, 0) + 1
                self.memo["crashes"][name] = n
                what = f"exit code {returncode}" if returncode is not None else "ended without finishing"
                if n >= self.max_crashes:
                    self.memo["held"][name] = f"its worker ended unexpectedly {n} times ({what}); " \
                                              f"see logs/{name}/worker.out, then run with --retry-failed"
                    log.error("%s: held back: %s", name, self.memo["held"][name])
                else:
                    self.not_before[name] = time.monotonic() + min(self.cooldown_s, 10.0)
                    log.warning("%s: its worker ended unexpectedly (%s); it will be started once more",
                                name, what)
        self._save_memo()
        if role == "lane" and st["status"] in TERMINAL:
            self._refresh_report()

    def _refresh_report(self) -> None:
        try:
            write_summary(self.cfg, self.all_jobs, self.store)
        except Exception as exc:  # noqa: BLE001 - the report must never stop the batch
            log.warning("could not update the summary and report (%s)", exc)

    # ------------------------------------------------------------------ one look at everything
    def tick(self) -> bool:
        """Reap ended workers and fill free slots. False when there is nothing left to do or wait for."""
        if self.cfg.stop_file.exists() and not self.stopping:
            log.info("found %s: no new jobs; workers stop after their current step", self.cfg.stop_file)
            self.stopping = True
        ended = [(name, p.returncode) for name, p in self.children.items() if p.poll() is not None]
        # in the order the jobs ended, not the order they were started: the run of failures at
        # one step depends on it when both lanes end between two looks
        ended.sort(key=lambda e: self.store.load(e[0]).get("updated", ""))
        for name, rc in ended:
            self._ended(name, self.memo["workers"].get(name, {}).get("role", "lane"), rc)
            del self.children[name]         # only now: a look that fails above is repeated whole
        locked = set(active_workers(self.cfg))
        starting = set()
        for name in [n for n in self.memo["workers"] if n not in self.children and n not in locked]:
            # an earlier supervisor's worker
            if name not in self.seen and self._age_s(self.memo["workers"][name]) < self.start_grace_s:
                starting.add(name)          # started moments ago: it may not have its lock yet
                continue
            # No lock is not proof that it is gone: on a loaded PC a worker can take longer than
            # the grace to reach its lock, and one that is ending lets go of the lock a moment
            # before its process ends. Its lane is given away only when its process is certainly
            # not that worker any more; "could not find out" keeps the lane taken.
            pid = self.memo["workers"][name].get("pid")
            if pid and worker_process_state(int(pid), name) is not False:
                if name not in self._slow:
                    self._slow.add(name)
                    log.info("%s: worker %s holds no lock yet (or any more) but its process is there; "
                             "its slot stays taken", name, pid)
                starting.add(name)
                continue
            self._slow.discard(name)
            self._ended(name, self.memo["workers"][name].get("role", "lane"), None, watched=name in self.seen)
        self.seen |= locked - set(self.children)
        busy = locked | set(self.children) | starting
        if self.cfg.stop_file.exists() and not self.stopping:      # again: STOP may have come with an exit
            log.info("found %s: no new jobs; workers stop after their current step", self.cfg.stop_file)
            self.stopping = True
        roles = {n: self.memo["workers"].get(n, {}).get("role", "lane") for n in busy}

        states = {j.name: self.store.load(j.name) for j in self.jobs}
        waiting = [j for j in self.jobs if j.name not in busy and self._open(states[j.name], j)
                   and time.monotonic() >= self.not_before.get(j.name, 0)]
        cooling = any(j.name not in busy and self._open(states[j.name], j) for j in self.jobs) and not waiting
        started: list[tuple[str, str]] = []
        if not self.stopping and not self.memo["breaker"]:
            by_name = {j.name: j for j in self.all_jobs}
            # Two jobs that share a run (a co-assembly and one of its samples) never download at
            # the same time: both would fill, and could delete, the same file in the .sra cache.
            in_use = {r.acc for n in busy if n in by_name for r in by_name[n].runs}
            waiting = [j for j in waiting if not in_use & {r.acc for r in j.runs}]

            def take(job):
                waiting.remove(job)
                in_use.update(r.acc for r in job.runs)
                waiting[:] = [j for j in waiting if not in_use & {r.acc for r in j.runs}]
            lane_jobs = [by_name[n] for n, r in roles.items() if r == "lane" and n in by_name]
            n_lane = sum(1 for r in roles.values() if r == "lane")
            alone = any(j.is_coassembly for j in lane_jobs)
            while n_lane < self.lanes and waiting and not alone:
                job = next((j for j in waiting if self._reads_ready(states[j.name], j)), waiting[0])
                if job.is_coassembly:
                    if n_lane:
                        # it runs with no other lane busy; meanwhile any single-run job goes first
                        job = next((j for j in waiting if not j.is_coassembly), None)
                        if job is None:
                            break
                    else:
                        alone = True
                take(job)
                started.append((job.name, "lane"))
                self._spawn(job, "lane")
                n_lane += 1
            n_fetch = sum(1 for r in roles.values() if r == "fetch")
            ready = sum(1 for j in self.jobs if j.name not in busy and self._open(states[j.name], j)
                        and self._reads_ready(states[j.name], j) and (j.name, "lane") not in started)
            for job in [j for j in waiting if self._needs_fetch(states[j.name], j)]:
                if n_fetch >= self.fetch_slots or ready + n_fetch >= self.fetch_ahead:
                    break
                if not self._room_to_fetch(job):
                    break       # in list order: a later, smaller job must not use up the room
                take(job)
                started.append((job.name, "fetch"))
                self._spawn(job, "fetch")
                n_fetch += 1
        self._write_status(states, busy | {n for n, _ in started})
        if busy or started:
            self._cloud_deadline = None
            return True
        if self.stopping or self.memo["breaker"]:
            return False
        if waiting or cooling:
            self._cloud_deadline = None
            return True
        return self._wait_for_cloud(states)

    def _wait_for_cloud(self, states: dict) -> bool:
        """Nothing else to do: wait for cloud QC results as the plain runner does, for up to
        [qc] remote_wait_minutes, then end (a later run finishes the jobs)."""
        at_cloud = [j.name for j in self.jobs if self._at_cloud(states[j.name], j)]
        if not at_cloud:
            return False
        if self._cloud_deadline is None:
            minutes = float(self.cfg.raw["qc"]["remote_wait_minutes"])
            self._cloud_deadline = time.monotonic() + minutes * 60
            if minutes > 0:
                log.info("%d job(s) waiting for cloud QC; checking for up to %.0f min", len(at_cloud), minutes)
        if time.monotonic() < self._cloud_deadline:
            return True
        log.info("%d job(s) still waiting for cloud QC: %s. Run again once the results are in %s.",
                 len(at_cloud), ", ".join(at_cloud), self.cfg.raw["qc"]["remote_inbox"])
        return False

    @staticmethod
    def _age_s(worker: dict) -> float:
        try:
            started = datetime.datetime.fromisoformat(worker.get("started", ""))
            return (datetime.datetime.now(started.tzinfo) - started).total_seconds()
        except (TypeError, ValueError):
            return float("inf")

    def _room_to_fetch(self, job: Job) -> bool:
        r = self.cfg.run
        need = fetch_estimate_gb(self.cfg, job) + float(r["min_free_work_gb"]) \
            + float(r["assembly_scratch_gb"]) * self.lanes
        return free_gb(self.cfg.work) >= need

    def _write_status(self, states: dict, busy: set[str]) -> None:
        counts: dict[str, int] = {}
        for j in self.jobs:
            key = "running" if j.name in busy else "held" if j.name in self.memo["held"] \
                else "cloud_qc" if self._at_cloud(states[j.name], j) else states[j.name]["status"]
            counts[key] = counts.get(key, 0) + 1
        running = []
        for name in sorted(busy):
            st = states.get(name) or self.store.load(name)
            w = self.memo["workers"].get(name, {})
            running.append({"job": name, "role": w.get("role", "lane"), "pid": w.get("pid"),
                            "started": w.get("started", ""),
                            "step": next((s for s in STAGES if st["stages"][s]["status"] == "running"), "")})
        status = {"lanes": self.lanes, "fetch_slots": self.fetch_slots, "fetch_ahead": self.fetch_ahead,
                  "stopping": self.stopping, "breaker": self.memo["breaker"], "counts": counts,
                  "running": running, "held": self.memo["held"]}
        if status != self._last_status:
            try:
                atomic_write_json(self.dir / "status.json", dict(status, updated=now(), pid=os.getpid()))
                self._last_status = status
            except OSError as exc:      # e.g. open in another program; it is rewritten at the next change
                log.debug("could not write status.json (%s)", exc)

    # ------------------------------------------------------------------ the loop
    def run(self) -> int:
        cfg = self.cfg
        for d in (cfg.work, cfg.data, cfg.state_dir, cfg.logs_dir, cfg.results_dir, self.dir):
            d.mkdir(parents=True, exist_ok=True)
        lock = RunnerLock(cfg.data / "supervisor.lock")
        if not lock.acquire():
            log.error("another supervisor is already working on %s", cfg.data)
            return 3
        plain = RunnerLock(cfg.data / "runner.lock")
        if not plain.acquire():
            lock.release()
            log.error("a plain runner (or reset, ani, import-graphs) is working on %s; let it finish or "
                      "stop it first", cfg.data)
            return 3
        plain.release()
        try:
            if adopt_marker(cfg).exists():
                log.error("a 'supervisor adopt' into %s was interrupted; run the same adopt command again "
                          "to finish it", cfg.data)
                return 3
            self._load_memo()
            if self.retry_failed:           # --retry-failed is also the way out of a hold and a stop
                self.memo.update(held={}, crashes={}, streak=["", 0], breaker="")
            elif self.memo["breaker"]:
                log.error("%s when the supervisor last ran. Fix the cause, then run with --retry-failed.",
                          self.memo["breaker"])
                return 4
            if cfg.stop_file.exists():      # only once it is certain this run goes ahead
                cfg.stop_file.unlink()      # a STOP from the previous session must not stop this one
            found = active_workers(cfg)
            if found:
                log.info("found %d worker(s) already running: %s", len(found), ", ".join(found))
            log.info("%d jobs in the list; %d lane(s), %d download slot(s), up to %d downloaded ahead",
                     len(self.jobs), self.lanes, self.fetch_slots, self.fetch_ahead)
            trouble = 0
            while True:
                try:
                    if not self.tick():
                        break
                    trouble = 0
                except OSError as exc:
                    # A file held for a moment by a worker, antivirus or Excel must not end the
                    # supervisor: the workers do not need it, and the next look starts afresh.
                    trouble += 1
                    if trouble >= 20:
                        raise
                    log.warning("could not complete a look at the jobs (%s); trying again", exc)
                time.sleep(self.poll_s)
            self._refresh_report()
        except KeyboardInterrupt:
            log.info("supervisor stopped; its %d worker(s) carry on. Start it again to go on handing out "
                     "jobs, or run 'stop' to end the workers too.", len(self.children))
            return 130
        finally:
            lock.release()
        if self.memo["breaker"]:
            return 4
        failed = [j.name for j in self.jobs if self.store.load(j.name)["status"] == "failed"]
        if failed or self.memo["held"]:
            log.warning("%d job(s) failed, %d held back. See %s; run again with --retry-failed after fixing.",
                        len(failed), len(self.memo["held"]), cfg.data / "pilot_summary.tsv")
        return 0


# --------------------------------------------------------------------------- commands

def _pid_alive(pid: int) -> bool | None:
    """Is there a running process with this number? None when that cannot be told."""
    if IS_WINDOWS:
        import ctypes
        from ctypes import wintypes
        k32 = ctypes.WinDLL("kernel32", use_last_error=True)
        k32.OpenProcess.restype = wintypes.HANDLE
        k32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
        k32.GetExitCodeProcess.argtypes = [wintypes.HANDLE, ctypes.POINTER(wintypes.DWORD)]
        k32.CloseHandle.argtypes = [wintypes.HANDLE]
        h = k32.OpenProcess(0x1000, False, int(pid))        # PROCESS_QUERY_LIMITED_INFORMATION
        if not h:
            return False if ctypes.get_last_error() == 87 else None     # 87: no such process
        try:
            code = wintypes.DWORD()
            if not k32.GetExitCodeProcess(h, ctypes.byref(code)):
                return None
            return code.value == 259                        # STILL_ACTIVE
        finally:
            k32.CloseHandle(h)
    try:
        os.kill(int(pid), 0)
        return True
    except ProcessLookupError:
        return False
    except OSError:
        return None


def worker_process_state(pid: int, job_name: str) -> bool | None:
    """Is process `pid` a pilot_runner worker for this job, going by its command line?

    True or False only when that is certain; None when it could not be found out (the lookup
    failed or timed out, as PowerShell can on a loaded PC). The two callers read None their own
    safe way: `stop --now` ends nothing on it, and the supervisor frees no lane on it.
    A pid from supervisor.json can be stale, and Windows hands pids out again, so the number
    alone says nothing.
    """
    try:
        alive = _pid_alive(int(pid))
        if alive is False:
            return False
        if IS_WINDOWS:
            r = subprocess.run(["powershell", "-NoProfile", "-Command",
                                f"$p = Get-CimInstance Win32_Process -Filter 'ProcessId={int(pid)}' -ErrorAction Stop; "
                                "'found=' + [int]($null -ne $p); if ($p) { $p.CommandLine }"],
                               capture_output=True, text=True, timeout=60)
            if r.returncode != 0 or "found=" not in r.stdout:
                return None
            head, _, line = r.stdout.partition("found=")
            if line.startswith("0"):
                return False                    # no such process
            line = line[1:]
        else:
            line = Path(f"/proc/{int(pid)}/cmdline").read_bytes().replace(b"\0", b" ").decode("utf-8", "replace")
    except FileNotFoundError:
        return None if IS_WINDOWS else False    # Linux: no /proc entry, the process is gone
    except (OSError, ValueError, subprocess.SubprocessError):
        return None
    words = [w.strip('"\'') for w in line.split()]
    # the job as a word of its own: a worker for SRR12 is not one for SRR1
    return "pilot_runner" in line and "--worker" in words and job_name in words


def is_worker_process(pid: int, job_name: str) -> bool:
    """True only if it is certain that `pid` is a worker for this job. Unknown counts as "no":
    nothing is ended on a guess."""
    return worker_process_state(pid, job_name) is True


def _kill_tree(pid: int) -> bool:
    if IS_WINDOWS:
        return subprocess.run(["taskkill", "/F", "/T", "/PID", str(pid)], capture_output=True).returncode == 0
    try:
        os.killpg(pid, signal.SIGTERM)      # the worker leads its own session
        return True
    except (ProcessLookupError, PermissionError):
        return False


def cmd_stop(cfg: Config, a) -> int:
    cfg.data.mkdir(parents=True, exist_ok=True)
    cfg.stop_file.write_text("")
    print(f"created {cfg.stop_file}: no new jobs start, and each worker stops after its current step")
    if a.now:
        busy = set(active_workers(cfg))
        try:
            memo = json.loads((cfg.data / "supervisor" / "supervisor.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            memo = {}
        workers = memo.get("workers") or {}
        kept: set[str] = set()      # workers that could not be ended: they stop after their step
        # Also the workers the supervisor has started that hold no lock yet: a worker's Python can
        # take seconds to come up on a loaded PC, and such a worker would otherwise outlive this.
        for name in sorted(busy | set(workers)):
            pid = (workers.get(name) or {}).get("pid")
            known = bool(pid) and is_worker_process(int(pid), name)
            if name not in busy:
                # no lock: ended already, or still starting. If it is starting and cannot be
                # ended here, it finds STOP when it takes its lock and ends without doing a step.
                if known and _kill_tree(int(pid)):
                    print(f"{name}: worker {pid} was still starting; told to end")
                continue
            if not known:
                print(f"{name}: NOT ended: its worker's process could not be identified for certain; "
                      "it stops after its current step")
                kept.add(name)
            elif _kill_tree(int(pid)):
                print(f"{name}: worker {pid} told to end; its current step is redone next time")
            else:
                print(f"{name}: worker {pid} could NOT be ended; it stops after its current step")
                kept.add(name)
        # A worker that took its lock after the first look ends by itself at once (STOP is there);
        # wait for it too, so that "still running" names only workers that are really staying.
        end = time.monotonic() + 30
        still = set(active_workers(cfg))
        while still - kept and time.monotonic() < end:
            time.sleep(0.5)
            still = set(active_workers(cfg))
        if still:
            print(f"still running: {', '.join(sorted(still))}")
            return 1
    return 0


def cmd_status(cfg: Config, a) -> int:
    jobs = build_jobs(cfg)
    sel = select_jobs(jobs, cfg, only=a.only or None, slices=a.slice or None, limit=a.limit,
                      no_coassembly=a.no_coassembly)
    store = StateStore(cfg.state_dir)
    try:
        memo = json.loads((cfg.data / "supervisor" / "supervisor.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        memo = {}
    sup = RunnerLock(cfg.data / "supervisor.lock")
    alive = not sup.acquire() if cfg.data.is_dir() else False
    if not alive and cfg.data.is_dir():
        sup.release()
    busy = active_workers(cfg) if cfg.data.is_dir() else []
    print(f"supervisor: {'running' if alive else 'not running'}"
          + (f"; STOP file present" if cfg.stop_file.exists() else "")
          + (f"; stopped: {memo['breaker']}" if memo.get("breaker") else ""))
    print("\nrunning\trole\tstep\tstarted")
    for name in busy:
        st = store.load(name)
        w = (memo.get("workers") or {}).get(name, {})
        step = next((s for s in STAGES if st["stages"][s]["status"] == "running"), "")
        print(f"{name}\t{w.get('role', '?')}\t{step}\t{w.get('started', '')}")
    counts: dict[str, int] = {}
    nxt = []
    held = memo.get("held") or {}
    for j in sel:
        st = store.load(j.name)
        key = "running" if j.name in busy else "held" if j.name in held \
            else "cloud_qc" if st["status"] not in TERMINAL and st["stages"]["qc"]["status"] == "remote" \
            and not result_ready(cfg, j.name) else st["status"]
        counts[key] = counts.get(key, 0) + 1
        if key == "pending" and len(nxt) < 5:
            nxt.append(j.name + (" (reads down)" if st["stages"]["fetch"]["status"] == "done"
                                 and st["stages"]["assemble"]["status"] != "done"
                                 and (cfg.work / j.name / "fetch").is_dir() else ""))
    print("\n" + ", ".join(f"{v} {k}" for k, v in sorted(counts.items())))
    if nxt:
        print("next: " + ", ".join(nxt))
    for name, why in held.items():
        print(f"held: {name}: {why}")
    return 0


def cmd_adopt(cfg: Config, a) -> int:
    """Move a plain runner's jobs (a lane folder of the two-copies fallback) into this data folder."""
    src = Path(a.src)
    if not (src / "state").is_dir():
        print(f"{src} has no state folder; give the other runner's [paths] data folder", file=sys.stderr)
        return 2
    if src.resolve() == cfg.data.resolve():
        print("--from is this config's own data folder", file=sys.stderr)
        return 2
    for d in (cfg.data, cfg.state_dir, cfg.results_dir, cfg.logs_dir, cfg.work):
        d.mkdir(parents=True, exist_ok=True)
    sup = RunnerLock(cfg.data / "supervisor.lock")
    if not sup.acquire():
        print("a supervisor is running on this data folder; stop it first", file=sys.stderr)
        return 3
    here, why = acquire_batch_lock(cfg, for_adopt=True)
    there = RunnerLock(src / "runner.lock")
    there_sup = RunnerLock(src / "supervisor.lock")
    try:
        if here is None:
            print(f"this data folder is in use ({why}); stop it first", file=sys.stderr)
            return 3
        src_busy = [p.name[:-len(".lock")] for p in sorted((src / "locks").glob("*.lock"))
                    if not _free(p)] if (src / "locks").is_dir() else []
        if not there.acquire() or not there_sup.acquire() or src_busy:
            print(f"a runner, supervisor or worker is still working on {src}"
                  + (f" ({', '.join(src_busy[:5])})" if src_busy else "") + "; stop it first (STOP file)",
                  file=sys.stderr)
            return 3
        # From here until the end the two folders are in between: nothing may start on this one.
        resuming = adopt_marker(cfg).exists()       # an earlier adopt was cut off part-way
        adopt_marker(cfg).parent.mkdir(parents=True, exist_ok=True)
        adopt_marker(cfg).write_text(f"{src}\n", encoding="utf-8")
        store = StateStore(cfg.state_dir)
        known = {j.name for j in build_jobs(cfg)}
        moved = refused = 0
        for state_file in sorted((src / "state").glob("*.json")):
            name = state_file.stem
            pairs = [(src / "results" / name, cfg.results_dir / name), (src / "logs" / name, cfg.logs_dir / name)]
            if a.src_work:
                pairs.append((Path(a.src_work) / name, cfg.work / name))
            if name not in known:
                print(f"{name}: not a job of this config; left where it is")
                refused += 1
                continue
            # never over anything: a job with work on both sides is for a person to sort out
            clash = [str(dst) for s, dst in pairs if s.exists() and dst.exists()]
            if (cfg.work / name).exists() and str(cfg.work / name) not in clash and not resuming:
                # scratch already here under this name: old reads must never meet the adopted state
                clash.append(str(cfg.work / name))
            if store.path(name).exists():
                mine = store.load(name)
                if mine["status"] != "pending" or any(mine["stages"][s]["status"] != "pending" for s in STAGES):
                    clash.append(str(store.path(name)))
            if clash:
                print(f"{name}: NOT moved, it already has work here: {', '.join(clash)}")
                refused += 1
                continue
            for s, dst in pairs:
                if s.exists():
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    shutil.move(str(s), str(dst))
            # last: until then the job still counts as the source's. shutil.move, because the two
            # data folders may be on different drives.
            shutil.move(str(state_file), str(store.path(name)))
            store.recover(name)
            store.note(name, f"adopted from {src}")
            moved += 1
        write_summary(cfg, build_jobs(cfg), store, refresh_report=False)
        adopt_marker(cfg).unlink(missing_ok=True)       # every job is whole on one side or the other
        print(f"{moved} job(s) moved here, {refused} left in {src}")
        return 1 if refused else 0
    finally:
        there.release()
        there_sup.release()
        if here is not None:
            here.release()
        sup.release()


def _free(lock_path: Path) -> bool:
    probe = RunnerLock(lock_path)
    if probe.acquire():
        probe.release()
        return True
    return False


def goes_through_resman(cfg: Config) -> bool:
    """Every assembly command starts the resman wrapper: one of its first arguments is the
    program resman.py (or resman, resman.exe) itself, not merely a path with that word in it."""
    names = ["assemble"] + (["assemble_single"] if cfg.has_command("assemble_single") else [])
    return all(any(Path(str(x).replace("\\", "/")).name.lower() in ("resman.py", "resman", "resman.exe")
                   for x in cfg.raw["commands"][n][:4]) for n in names)


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="pilot_runner.supervisor", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p, selection=True):
        p.add_argument("--config", required=True, help="the TOML settings file, the same one the workers get")
        p.add_argument("-v", "--verbose", action="store_true")
        if selection:
            p.add_argument("--only", nargs="*", help="only these jobs (accessions or co_<name>)")
            p.add_argument("--slice", nargs="*", help="only these shortlist slices")
            p.add_argument("--limit", type=int, help="only the first N selected jobs")
            p.add_argument("--no-coassembly", action="store_true", help="leave out co-assembly sets")

    p = sub.add_parser("run", help="work through the list, or carry on")
    common(p)
    p.add_argument("--lanes", type=int, default=2, help="jobs assembling at once (default 2)")
    p.add_argument("--fetch-slots", type=int, default=1, help="downloads ahead running at once (default 1)")
    p.add_argument("--fetch-ahead", type=int, help="jobs with reads waiting, at most (default [run] fetch_ahead)")
    p.add_argument("--retry-failed", action="store_true",
                   help="give failed and held jobs another go, and clear a stop after repeated failures")
    p.add_argument("--poll", type=float, default=5.0, help="seconds between looks (default 5)")
    p.add_argument("--unmanaged", action="store_true",
                   help="allow more than one lane although [commands] assemble does not go through resman")
    common(sub.add_parser("status", help="what is running and what is waiting"))
    p = sub.add_parser("stop", help="create the STOP file: nothing new starts, workers finish their step")
    common(p, selection=False)
    p.add_argument("--now", action="store_true", help="also end the running workers at once")
    p = sub.add_parser("adopt", help="move a plain runner's jobs into this data folder (both stopped)")
    common(p, selection=False)
    p.add_argument("--from", dest="src", required=True, help="the other runner's [paths] data folder")
    p.add_argument("--from-work", dest="src_work", help="the other runner's [paths] work folder (scratch)")
    return ap


def main(argv: list[str] | None = None) -> int:
    a = build_parser().parse_args(argv)
    try:
        cfg = load_config(a.config)
        if a.cmd == "stop":
            return cmd_stop(cfg, a)
        if a.cmd == "status":
            return cmd_status(cfg, a)
        if a.cmd == "adopt":
            return cmd_adopt(cfg, a)
        if a.lanes > 1 and not a.unmanaged and not goes_through_resman(cfg):
            print("more than one lane needs the assembly to go through resman ([commands] assemble starts "
                  "with the resman wrapper), so two assemblies never take more memory than the PC has. "
                  "Use --lanes 1, or --unmanaged if something else guards the memory.", file=sys.stderr)
            return 2
        jobs = build_jobs(cfg)
        sel = select_jobs(jobs, cfg, only=a.only or None, slices=a.slice or None, limit=a.limit,
                          no_coassembly=a.no_coassembly)
    except (ConfigError, OSError) as exc:
        print(f"config error: {exc}", file=sys.stderr)
        return 2
    root = logging.getLogger("pilot_runner")
    root.setLevel(logging.DEBUG if a.verbose else logging.INFO)
    root.handlers.clear()
    fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", "%Y-%m-%d %H:%M:%S")
    cfg.logs_dir.mkdir(parents=True, exist_ok=True)
    for h in (logging.StreamHandler(sys.stdout),
              logging.FileHandler(cfg.logs_dir / "supervisor.log", encoding="utf-8")):
        h.setFormatter(fmt)
        root.addHandler(h)
    return Supervisor(cfg, sel, jobs, lanes=a.lanes, fetch_slots=a.fetch_slots, fetch_ahead=a.fetch_ahead,
                      retry_failed=a.retry_failed, poll_s=a.poll).run()


if __name__ == "__main__":
    sys.exit(main())
