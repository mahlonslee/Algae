"""The run loop: downloads a job or two ahead, assembles one job at a time, and resumes.

Two threads share the work:

* the fetcher downloads and converts reads for upcoming jobs, at most `fetch_ahead`
  jobs ahead of the one being assembled, and waits out network drops;
* the main thread takes jobs in shortlist order through assembly, binning, the
  eukaryote check, placement and archiving, one job at a time.

Every finished step is recorded in the job's state file before anything else happens,
so the runner can be stopped at any moment (Ctrl+C, a crash, a Windows Update restart)
and started again with the same command. It skips what is done and redoes only the
step that was interrupted.
"""

from __future__ import annotations

import logging
import shutil
import signal
import threading
import time
import traceback
from pathlib import Path

from .config import Config
from .jobs import Job
from .report import write_summary
from .stages import (STAGE_FUNCS, Context, NotEnoughDisk, StageError, fetch_estimate_gb,
                     read_archive_stamps)
from .remote_qc import RemoteWait, result_ready
from .state import INPUTS, STAGES, StateStore, now
from .system import (RunnerLock, Stopped, aside_dir, dir_size, free_gb, prevent_sleep, promote_dir,
                     recover_aside, remove_tree)
from .transfer import export_dir, export_graph, is_exported

log = logging.getLogger("pilot_runner")


def worker_lock_path(cfg: Config, job_name: str) -> Path:
    """The lock a worker (`run --worker --only JOB`) holds on its one job."""
    return cfg.data / "locks" / f"{job_name}.lock"


def active_workers(cfg: Config) -> list[str]:
    """Jobs that a worker is on right now (their lock cannot be taken)."""
    busy = []
    folder = cfg.data / "locks"
    if folder.is_dir():
        for path in sorted(folder.glob("*.lock")):
            probe = RunnerLock(path)
            if probe.acquire():
                probe.release()
            else:
                busy.append(path.name[:-len(".lock")])
    return busy


def _acquire_patiently(lock: RunnerLock, seconds: float = 1.0) -> bool:
    """Take a lock, trying again for a moment.

    Other workers and the supervisor look at these locks by taking and dropping them
    (active_workers, a starting worker's look at runner.lock). Such a look lasts well under a
    millisecond, but a worker that starts in that instant must not mistake it for a holder.
    """
    end = time.monotonic() + seconds
    while True:
        if lock.acquire():
            return True
        if time.monotonic() >= end:
            return False
        time.sleep(0.05)


def adopt_marker(cfg: Config) -> Path:
    """Present while `supervisor adopt` is moving another runner's jobs into this data folder."""
    return cfg.data / "supervisor" / "adopt.incomplete"


def acquire_batch_lock(cfg: Config, for_adopt: bool = False) -> tuple[RunnerLock | None, str]:
    """The lock of the plain runner and of every command that needs the runner stopped.

    Returns (lock, "") or (None, why). It is refused while another holder has it, while any
    worker is on a job (a plain runner tidies every job's folders, a worker's included), while
    a supervisor runs (between two workers it holds no job lock, and would go on starting
    workers), and after an interrupted `supervisor adopt`. for_adopt: the caller is adopt
    itself, which holds the supervisor's lock.
    """
    lock = RunnerLock(cfg.data / "runner.lock")
    if not lock.acquire():
        return None, "another pilot runner is already working on this data folder"
    if not for_adopt:
        sup = RunnerLock(cfg.data / "supervisor.lock")
        if not sup.acquire():
            lock.release()
            return None, "a supervisor is running on this data folder; stop it first (supervisor stop)"
        sup.release()
        if adopt_marker(cfg).exists():
            lock.release()
            return None, (f"a 'supervisor adopt' into this data folder was interrupted ({adopt_marker(cfg)}); "
                          "run the same adopt command again to finish it")
    busy = active_workers(cfg)
    if busy:
        lock.release()
        return None, ("workers are running (" + ", ".join(busy[:5]) + ("..." if len(busy) > 5 else "")
                      + "); stop them first (STOP file), or start jobs through the supervisor")
    return lock, ""


def _stamp(stage_state: dict) -> str:
    """Identifies one run of a step: when it finished, and which attempt it was."""
    return f"{stage_state.get('finished', '')}#{stage_state.get('attempts', 0)}"


class Runner:
    def __init__(self, cfg: Config, jobs: list[Job], *, retry_failed: bool = False,
                 all_jobs: list[Job] | None = None, until: str | None = None, export: str | None = None,
                 worker: bool = False):
        if until not in (None, "assemble", "fetch"):
            raise ValueError(f"--until {until}: only 'assemble' and 'fetch' are supported")
        if until == "fetch" and not worker:
            raise ValueError("--until fetch is for a worker (--worker)")
        if worker and len(jobs) != 1:
            raise ValueError(f"a worker runs exactly one job, not {len(jobs)}")
        self.cfg = cfg
        # A worker is one of several runners sharing the data folder, each on one job, started
        # by a supervisor. It locks only its job, touches only its job's folders, leaves the
        # STOP file, the summary and the report to the supervisor.
        self.worker = worker
        # "assemble": assemble and export, nothing after. "fetch": download only, reads stay.
        self.until = until
        self.export = export_dir(cfg, export)
        self.jobs = jobs
        self.all_jobs = all_jobs or jobs      # for the summary table
        self.retry_failed = retry_failed
        self.store = StateStore(cfg.state_dir)
        self.stop_now = threading.Event()
        self.stop_after = threading.Event()
        self.cond = threading.Condition()
        self.claims: dict[str, str] = {}          # job -> "fetcher" | "main"
        self.fetcher_done = False
        self.current_main: str | None = None
        self.breaker = ""

    # ------------------------------------------------------------------ helpers
    def ctx(self, job: Job) -> Context:
        return Context(self.cfg, job, self.stop_now, self.stop_after, self.reclaim_scratch)

    def status(self, job: Job, stage: str) -> str:
        return self.store.load(job.name)["stages"][stage]["status"]

    def job_status(self, job: Job) -> str:
        return self.store.load(job.name)["status"]

    def _check_stop_file(self) -> None:
        if self.cfg.stop_file.exists() and not self.stop_after.is_set():
            log.info("found %s: stopping after the current step", self.cfg.stop_file)
            self.stop_after.set()
            with self.cond:
                self.cond.notify_all()

    def _ensure_inputs(self, job: Job, stage: str) -> bool:
        """If a step's input folders are gone, reset the step that made them. True if all present."""
        c = self.ctx(job)
        for inp in INPUTS[stage]:
            if not c.stage_dir(inp).is_dir():
                if self._restore_from_archive(job, inp):
                    continue
                self.store.reset_from(job.name, inp, f"{inp} output missing, needed by {stage}")
                return False
        return True

    # Where each step's output is kept on the data disk once a job is archived.
    _ARCHIVED = {"assemble": "graph", "bin": "bins", "qc": "qc"}

    def _restore_from_archive(self, job: Job, stage: str) -> bool:
        """Copy a finished step's output back from the data disk to scratch. True if done.

        After archiving, scratch is emptied. Without this, `reset --from qc` (for example to
        redo the eukaryote check with a new database) would download and assemble the job
        again just to get back the bins that are already on D:.
        """
        st = self.store.load(job.name)["stages"][stage]
        if stage not in self._ARCHIVED or st["status"] != "done" or not st.get("finished"):
            return False
        c = self.ctx(job)
        archive = self.cfg.results_dir / job.name
        src = archive / self._ARCHIVED[stage]
        if not src.is_dir() or (stage == "bin" and not (src / "kept_bins").is_dir()):
            return False
        # Only if the archive holds this step's latest output: after a reset the step may have
        # run again in scratch since (and that scratch may since have been reclaimed).
        if read_archive_stamps(archive).get(stage) != _stamp(st):
            log.info("%s: the archived %s output is older than the last %s run; making it again",
                     job.name, stage, stage)
            return False
        need = dir_size(src) / 1e9
        keep = float(self.cfg.run["min_free_work_gb"])
        if free_gb(self.cfg.work) < need + keep:
            log.info("%s: no room on scratch to restore %s (%.0f GB) from the archive; making it again",
                     job.name, stage, need)
            return False
        final = c.stage_dir(stage)
        partial = final.with_name(final.name + ".partial")
        try:
            remove_tree(partial)
            shutil.copytree(src, partial)
            promote_dir(partial, final)
        except OSError as exc:
            log.warning("%s: could not restore %s from %s (%s); it will be made again", job.name, stage, src, exc)
            try:
                remove_tree(partial)
            except OSError:
                pass
            return False
        self.store.note(job.name, f"{stage}: output restored from the archive on the data disk")
        log.info("%s: %s output restored from %s", job.name, stage, src)
        return True

    def next_stage(self, job: Job) -> str | None:
        for _ in range(len(STAGES) + 1):
            st = self.store.load(job.name)
            nxt = next((s for s in STAGES if st["stages"][s]["status"] != "done"), None)
            if nxt is None or self._ensure_inputs(job, nxt):
                return nxt
        return None  # pragma: no cover

    # ------------------------------------------------------------------ one step
    def run_stage(self, job: Job, stage: str, **kwargs) -> bool:
        """Run one step. True on success; False when the job failed or the step was deferred.

        Raises Stopped."""
        c = self.ctx(job)
        final = c.stage_dir(stage)
        partial = final.with_name(final.name + ".partial")

        def start(st):
            s = st["stages"][stage]
            s.update(status="running", started=now(), error="")
            s["attempts"] = s.get("attempts", 0) + 1
            st["status"] = "running"
        self.store.update(job.name, start)
        log.info("%s: %s started", job.name, stage)
        t0 = time.monotonic()
        try:
            # File-system work sits inside the try too: a folder that Windows will not let go of
            # (antivirus, an orphaned tool) fails this job, not the whole batch.
            remove_tree(partial)
            if final.exists() and stage != "archive":  # left over from an earlier, reset attempt
                remove_tree(final)                     # (archived results are only replaced on success)
            partial.mkdir(parents=True)
            if stage == "archive":
                stages_now = self.store.load(job.name)["stages"]
                kwargs = dict(kwargs, stamps={s: _stamp(stages_now[s]) for s in self._ARCHIVED})
            facts = STAGE_FUNCS[stage](c, partial, **kwargs) or {}
            promote_dir(partial, final)
        except NotEnoughDisk as exc:
            if not kwargs.get("ahead_of_other_job"):
                return self._fail(job, stage, str(exc), t0, partial)
            remove_tree(partial)
            self.store.update(job.name, lambda st: (st["stages"][stage].update(status="pending"),
                                                   st.update(status="pending")))
            log.info("%s: no room to download ahead yet (%s); it will be fetched when its turn comes",
                     job.name, exc)
            return False
        except RemoteWait as exc:
            remove_tree(partial)
            first = self.store.load(job.name)["stages"][stage].get("status") != "remote"

            def wait(st):
                st["stages"][stage].update(status="remote", error="")
                st["stages"][stage]["attempts"] -= 1    # waiting is not an attempt
                st["status"] = "pending"
            self.store.update(job.name, wait)
            if first:
                self.store.note(job.name, f"{stage}: {exc}")
            log.info("%s: %s handed to a cloud session (%s); going on with the next job", job.name, stage, exc)
            return False
        except Stopped:
            self.store.update(job.name, lambda st: (st["stages"][stage].update(status="pending"),
                                                   st.update(status="pending")))
            self.store.note(job.name, f"{stage}: stopped by the user, will run again")
            log.info("%s: %s stopped; it will run again next time", job.name, stage)
            raise
        except Exception as exc:  # noqa: BLE001 - every failure is recorded, then the next job runs
            msg = str(exc) if isinstance(exc, StageError) else f"{type(exc).__name__}: {exc}"
            if not isinstance(exc, StageError):
                c.log_path(stage).parent.mkdir(parents=True, exist_ok=True)
                with open(c.log_path(stage), "a", encoding="utf-8") as fh:
                    fh.write(traceback.format_exc())
            return self._fail(job, stage, msg, t0, partial)

        def done(st):
            st["stages"][stage].update(status="done", finished=now(),
                                       seconds=round(time.monotonic() - t0), facts=facts)
            st["status"] = "pending" if stage != "archive" else "done"
        self.store.update(job.name, done)
        log.info("%s: %s done in %.1f min", job.name, stage, (time.monotonic() - t0) / 60)
        try:
            self._after_stage(job, stage)
        except OSError as exc:
            log.warning("%s: clean-up after %s failed (%s); it will be retried later", job.name, stage, exc)
        return True

    def _fail(self, job: Job, stage: str, msg: str, t0: float, partial: Path) -> bool:
        def fail(st):
            st["stages"][stage].update(status="failed", finished=now(), error=msg,
                                       seconds=round(time.monotonic() - t0))
            st.update(status="failed", error=f"{stage}: {msg}")
        self.store.update(job.name, fail)
        log.error("%s: %s FAILED: %s (log: %s)", job.name, stage, msg, self.ctx(job).log_path(stage))
        # Free what a retry does not need: the unfinished output and the reads. Finished steps
        # (graph, bins) stay so that a retry picks up at the failed step. If the scratch disk
        # later runs short, reclaim_scratch() removes failed jobs' leftovers, oldest first.
        try:
            remove_tree(partial)
            if stage != "fetch" and not self.cfg.run["keep_fastq"]:
                remove_tree(self.ctx(job).stage_dir("fetch"))
            remove_tree(self.ctx(job).job_dir / "tmp")
        except OSError as exc:
            log.warning("%s: could not clean up after the failure: %s", job.name, exc)
        return False

    def reclaim_scratch(self) -> bool:
        """Delete the scratch folder of the oldest failed job. True if anything was freed."""
        if self.cfg.run["keep_failed_work"]:
            return False
        with self.cond:
            busy = {self.current_main, *self.claims}
        failed = []
        for j in self.all_jobs:
            d = self.ctx(j).job_dir
            if j.name in busy or not d.exists():
                continue
            st = self.store.load(j.name)
            if st["status"] == "failed":
                failed.append((st.get("updated", ""), j, d))
        for _when, j, d in sorted(failed, key=lambda x: x[0]):
            guard = None
            if self.worker:
                # another worker may be retrying that job right now: only with its lock in hand
                guard = RunnerLock(worker_lock_path(self.cfg, j.name))
                if not guard.acquire():
                    continue
                if self.store.load(j.name)["status"] != "failed":
                    guard.release()
                    continue
            try:
                remove_tree(d)
                # still under the job's lock: a retry starting now must not have its first state
                # write overwritten by this note
                self.store.note(j.name, "scratch removed to make room; a retry will start from the reads")
            except OSError:
                continue
            finally:
                if guard is not None:
                    guard.release()
            log.info("%s: removed the failed job's scratch to make room", j.name)
            return True
        return False

    def _after_stage(self, job: Job, stage: str) -> None:
        r = self.cfg.run
        c = self.ctx(job)
        if stage == "assemble" and not r["keep_fastq"]:
            remove_tree(c.stage_dir("fetch"))      # frees the NVMe for the next download
        if stage == "archive":
            if not r["keep_work"]:
                remove_tree(c.job_dir)
            if not self.worker:
                write_summary(self.cfg, self.all_jobs, self.store)

    # ------------------------------------------------------------------ fetcher thread
    def _waiting_reads(self) -> int:
        """Jobs other than the current one whose reads are downloaded but not yet assembled."""
        n = 0
        current = self.current_main
        for j in self.active:
            if j.name == current or not self.ctx(j).stage_dir("fetch").is_dir():
                continue
            st = self.store.load(j.name)
            if st["status"] in ("failed", "skipped", "done"):
                continue
            if st["stages"]["fetch"]["status"] == "done" and st["stages"]["assemble"]["status"] != "done":
                n += 1
        return n

    def _fetcher(self) -> None:
        ahead = int(self.cfg.run["fetch_ahead"])
        try:
            for job in self.active:
                # Stay on this job until it is fetched, failed, or taken over by the main
                # thread. A download put off for lack of room is tried again here rather than
                # letting later, smaller jobs overtake it and use up the space.
                while True:
                    self._check_stop_file()
                    if self.stop_now.is_set() or self.stop_after.is_set():
                        return
                    claimed = False
                    with self.cond:
                        if self.claims.get(job.name) == "main":
                            break
                        st = self.store.load(job.name)
                        if st["status"] in ("failed", "skipped", "done") or \
                                st["stages"]["fetch"]["status"] == "done" or \
                                st["stages"]["assemble"]["status"] == "done":
                            break
                        ahead_of_other = self.current_main != job.name or self.until == "fetch"
                        if self._waiting_reads() < ahead and \
                                (not ahead_of_other or self._room_to_fetch_ahead(job)):
                            self.claims[job.name] = "fetcher"
                            claimed = True
                        else:
                            self.cond.wait(timeout=10)
                    if not claimed:
                        continue
                    try:
                        self.run_stage(job, "fetch", ahead_of_other_job=ahead_of_other)
                    finally:
                        with self.cond:
                            self.claims.pop(job.name, None)
                            self.cond.notify_all()
                    if self.store.load(job.name)["stages"]["fetch"]["status"] == "pending":
                        # Deferred for lack of room: try again only once the main thread has
                        # moved on (space may have been freed) or takes this job over itself.
                        seen = self.current_main
                        with self.cond:
                            while self.current_main == seen and self.claims.get(job.name) != "main" \
                                    and not (self.stop_now.is_set() or self.stop_after.is_set()):
                                self.cond.wait(timeout=10)
        except Stopped:
            pass
        except Exception:  # pragma: no cover - logged; the main thread fetches inline instead
            log.exception("download thread stopped unexpectedly; downloads continue one job at a time")
        finally:
            with self.cond:
                self.fetcher_done = True
                self.cond.notify_all()

    def _room_to_fetch_ahead(self, job: Job) -> bool:
        r = self.cfg.run
        need = fetch_estimate_gb(self.cfg, job) + float(r["min_free_work_gb"]) + float(r["assembly_scratch_gb"])
        # No reclaiming here: downloading early is optional and not worth a failed job's graph.
        return free_gb(self.cfg.work) >= need

    # ------------------------------------------------------------------ main loop
    def _wait_for_fetch(self, job: Job) -> None:
        """Wait while the fetcher works on this job; claim it for inline fetching otherwise."""
        with self.cond:
            while True:
                owner = self.claims.get(job.name)
                st = self.store.load(job.name)
                if st["stages"]["fetch"]["status"] in ("done", "failed") and owner != "fetcher":
                    return
                if owner is None:
                    self.claims[job.name] = "main"
                    return
                if owner == "main":
                    return
                if self.stop_now.is_set():
                    raise Stopped()
                self.cond.wait(timeout=5)

    def _prepare(self) -> None:
        self.active: list[Job] = []
        for job in self.jobs:
            if self.store.recover(job.name):
                log.info("%s: resuming after an interrupted step", job.name)
            if self.retry_failed and self.store.retry_failed(job.name):
                log.info("%s: retrying the failed step", job.name)
            st = self.store.load(job.name)
            if st["status"] == "skipped" and st.get("error", "").startswith("single-end") \
                    and self.cfg.has_command("assemble_single"):
                self.store.reset_from(job.name, "fetch", "assemble_single is now set")
                st = self.store.load(job.name)
            if not self.store.path(job.name).exists():
                self.store.save(st)
            if st["status"] == "done" and not self.cfg.run["keep_work"] and self.ctx(job).job_dir.exists():
                try:
                    remove_tree(self.ctx(job).job_dir)     # left by a stop just after archiving
                except OSError as exc:
                    log.warning("%s: could not delete its scratch folder (%s); it is left for now", job.name, exc)
            if st["status"] in ("done", "failed", "skipped"):
                continue
            if self.until == "assemble" and is_exported(self.export, job):
                # already exported, by this machine or (its manifest fetched back) by an earlier one
                continue
            if self.cfg.run["skip_single_end"] and any(r.layout == "SINGLE" for r in job.runs) \
                    and not self.cfg.has_command("assemble_single"):
                self.store.update(job.name, lambda s: s.update(
                    status="skipped", error="single-end run; set commands.assemble_single to include it"))
                log.info("%s: skipped (single-end)", job.name)
                continue
            self.active.append(job)
        # A worker tidies only its own job: the other folders belong to workers that are running.
        leftovers = (p for j in self.jobs for p in self.ctx(j).job_dir.glob("*.partial")) if self.worker \
            else self.cfg.work.glob("*/*.partial")
        for leftover in leftovers:
            log.info("removing unfinished output %s", leftover)
            try:
                remove_tree(leftover)
            except OSError as exc:
                # run_stage deletes it again before the step reuses the name
                log.warning("could not delete %s (%s); it is left for now", leftover, exc)
        for job in (self.jobs if self.worker else self.all_jobs):
            # an archive moved aside by promote_dir: put back after a crash, or deleted.
            # Only known jobs' own '<job>.old', so another folder is never touched.
            final = self.cfg.results_dir / job.name
            try:
                recover_aside(final)
            except OSError as exc:
                log.warning("could not tidy %s (%s); it is left for now", aside_dir(final), exc)

    def run(self) -> int:
        cfg = self.cfg
        for d in (cfg.work, cfg.data, cfg.state_dir, cfg.logs_dir, cfg.results_dir):
            d.mkdir(parents=True, exist_ok=True)
        if self.worker:
            lock = RunnerLock(worker_lock_path(cfg, self.jobs[0].name))
            if not _acquire_patiently(lock):
                log.error("%s: another worker is already on this job", self.jobs[0].name)
                return 3
            # Taken after the job lock: a plain runner starting at the same moment takes
            # runner.lock first and then looks for job locks, so at least one of the two backs off.
            batch = RunnerLock(cfg.data / "runner.lock")
            if not _acquire_patiently(batch):
                lock.release()
                log.error("%s: a plain runner (or reset, ani, import-graphs) holds %s; a worker cannot "
                          "run beside it", self.jobs[0].name, batch.path)
                return 3
            batch.release()
        else:
            lock, why = acquire_batch_lock(cfg)
            if lock is None:
                log.error("%s: %s", cfg.data, why)
                return 3
            if cfg.stop_file.exists():
                cfg.stop_file.unlink()  # a STOP from the previous session must not stop this one
        old_handlers = self._install_signals()
        if cfg.run["prevent_sleep"]:
            prevent_sleep(True)
        fetcher = None
        try:
            self._prepare()
            log.info("%d jobs to work on (%d in the list)", len(self.active), len(self.jobs))
            fetcher = threading.Thread(target=self._fetcher, name="fetcher", daemon=True)
            fetcher.start()
            limit = int(cfg.run["stop_after_same_failures"])
            streak: tuple[str, int] = ("", 0)
            for i, job in enumerate(self.active):
                self._check_stop_file()
                if self.stop_now.is_set() or self.stop_after.is_set():
                    break
                self._run_job(job)
                self._finish_remote(upto=i)      # earlier jobs whose cloud QC is back
                st = self.store.load(job.name)
                if st["status"] == "done":
                    streak = ("", 0)
                elif st["status"] == "failed":
                    step = next((s for s in STAGES if st["stages"][s]["status"] == "failed"), "?")
                    streak = (step, streak[1] + 1) if streak[0] == step else (step, 1)
                    if limit and streak[1] >= limit:
                        self.breaker = f"{limit} jobs in a row failed at {step}"
                        log.error("%s: stopping the batch, this looks like a setup problem, not bad samples. "
                                  "Last error: %s. Fix it, then run again with --retry-failed.",
                                  self.breaker, st.get("error", ""))
                        break
            if not self.breaker and not self.worker:
                # a worker does not sit on its lane waiting for the cloud: the supervisor starts
                # a worker again for the job once its result is back
                self._wait_for_remote()
            self.stop_after.set()
            with self.cond:
                self.cond.notify_all()
            while fetcher.is_alive():            # a timed join stays interruptible on Windows
                fetcher.join(timeout=1.0)
                if self.stop_now.is_set():
                    fetcher.join(timeout=5)
                    break
        except (Stopped, KeyboardInterrupt):
            self.stop_now.set()
            if fetcher is not None:
                fetcher.join(timeout=60)    # let it end its tool and record its state first
            log.info("stopped. Run the same command again to carry on where it left off.")
        finally:
            if not self.worker:
                write_summary(cfg, self.all_jobs, self.store)
            if cfg.run["prevent_sleep"]:
                prevent_sleep(False)
            self._restore_signals(old_handlers)
            lock.release()
        if self.breaker:
            return 4
        if self.stop_now.is_set() or (self.stop_after.is_set() and cfg.stop_file.exists()):
            return 130 if self.stop_now.is_set() else 0
        failed = [j.name for j in self.jobs if self.job_status(j) == "failed"]
        if failed:
            log.warning("%d job(s) failed: %s. See %s; rerun with --retry-failed after fixing.",
                        len(failed), ", ".join(failed[:10]), cfg.data / "pilot_summary.tsv")
        return 0

    def _run_job(self, job: Job) -> None:
        self.current_main = job.name
        try:
            while True:
                self._check_stop_file()
                if self.stop_now.is_set():
                    raise Stopped()
                if self.job_status(job) in ("failed", "skipped", "done"):
                    return
                if self.until == "assemble" and \
                        self.store.load(job.name)["stages"]["assemble"]["status"] == "done":
                    self._export(job)
                    return
                stage = self.next_stage(job)
                if stage is None:
                    return
                if self.until == "fetch" and stage != "fetch":
                    return      # the reads are down (or no longer needed); the lane takes it from here
                if stage == "fetch":
                    self._wait_for_fetch(job)
                    st = self.store.load(job.name)
                    fs = st["stages"]["fetch"]["status"]
                    if fs == "done" or st["status"] == "failed":
                        continue
                    if self.stop_after.is_set():
                        with self.cond:
                            self.claims.pop(job.name, None)
                        return
                    # A download-only worker never waits hours for room or fails the job for it:
                    # it puts the download off, and the supervisor tries again later.
                    ok = self.run_stage(job, "fetch", ahead_of_other_job=self.until == "fetch")
                    with self.cond:
                        self.claims.pop(job.name, None)
                        self.cond.notify_all()
                    if not ok:
                        return
                    continue
                if self.stop_after.is_set():
                    return
                if self._waiting_for_cloud(job, stage):
                    return
                if not self.run_stage(job, stage):
                    return
                if stage == "assemble":
                    with self.cond:
                        self.cond.notify_all()      # the fetcher may start the next download
        finally:
            self.current_main = None
            with self.cond:
                self.cond.notify_all()

    def _export(self, job: Job) -> None:
        """--until assemble: copy the finished graph to the export folder and free the scratch."""
        if is_exported(self.export, job):
            return
        graph = self.ctx(job).stage_dir("assemble")
        if not graph.is_dir():
            # assembled in an earlier session whose scratch is gone: make it again
            self.store.reset_from(job.name, "fetch", "graph missing before export")
            log.warning("%s: the graph is gone from scratch before it was exported; it will be made again "
                        "next time", job.name)
            return
        try:
            folder = export_graph(self.cfg, job, self.store.load(job.name), graph, self.export)
        except OSError as exc:
            log.error("%s: export to %s failed (%s); the graph stays in scratch, run again to retry",
                      job.name, self.export, exc)
            return
        self.store.note(job.name, f"graph exported to {folder}")
        log.info("%s: graph exported to %s", job.name, folder)
        if not self.cfg.run["keep_work"]:
            remove_tree(self.ctx(job).job_dir)

    # ------------------------------------------------------------------ cloud QC
    def _waiting_for_cloud(self, job: Job, stage: str) -> bool:
        """True if this step was handed to a cloud session and its result is not back yet."""
        return (stage == "qc" and self.status(job, "qc") == "remote"
                and not result_ready(self.cfg, job.name))

    def _remote_jobs(self, upto: int | None = None) -> list[Job]:
        jobs = self.active if upto is None else self.active[:upto]
        return [j for j in jobs if self.status(j, "qc") == "remote"]

    def _finish_remote(self, upto: int | None = None) -> None:
        """Finish the jobs whose cloud QC result has come back (place, archive)."""
        for job in self._remote_jobs(upto):
            if self.stop_now.is_set() or self.stop_after.is_set():
                return
            if result_ready(self.cfg, job.name):
                log.info("%s: cloud QC result is back; finishing the job", job.name)
                self._run_job(job)

    def _wait_for_remote(self) -> None:
        minutes = float(self.cfg.raw["qc"]["remote_wait_minutes"])
        if not self.cfg.raw["qc"]["remote"]:
            return
        self._finish_remote()
        left = self._remote_jobs()
        if left and minutes > 0:
            log.info("%d job(s) waiting for cloud QC; checking the inbox every minute for up to %.0f min",
                     len(left), minutes)
            end = time.monotonic() + minutes * 60
            while left and time.monotonic() < end:
                self._check_stop_file()
                if self.stop_now.is_set() or self.stop_after.is_set():
                    break
                if self.stop_now.wait(min(60.0, max(0.0, end - time.monotonic()))):
                    break
                self._finish_remote()
                left = self._remote_jobs()
        if left:
            log.info("%d job(s) still waiting for cloud QC: %s. Run again once the results are in %s.",
                     len(left), ", ".join(j.name for j in left), self.cfg.raw["qc"]["remote_inbox"])

    # ------------------------------------------------------------------ signals
    def _install_signals(self):
        if threading.current_thread() is not threading.main_thread():
            return {}
        old = {}

        def handler(signum, frame):
            if self.stop_now.is_set():
                raise KeyboardInterrupt
            # Only set the flag: taking locks inside a signal handler can deadlock, and every
            # wait in the runner wakes up on its own within a few seconds to look at it.
            self.stop_now.set()
        for name in ("SIGINT", "SIGTERM", "SIGBREAK"):
            sig = getattr(signal, name, None)
            if sig is not None:
                try:
                    old[sig] = signal.signal(sig, handler)
                except (ValueError, OSError):
                    pass
        return old

    def _restore_signals(self, old) -> None:
        for sig, h in old.items():
            try:
                signal.signal(sig, h)
            except (ValueError, OSError):
                pass
