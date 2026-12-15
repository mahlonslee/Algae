"""Operating-system helpers: running tools, disk and memory, sleep, locks, files.

Everything here works on native Windows and on Linux. The Windows-only parts use
ctypes against kernel32, so there are no dependencies outside the standard library.

On Windows every tool runs inside its own Job Object with "kill on close" set. If the
runner is stopped, crashes, or is closed with the console window, Windows ends the
tool and everything it started, so no orphaned assembler keeps writing into a folder
the next run is about to reuse. The job object also reports the peak memory of the
whole process tree, which is recorded for every step.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import socket
import stat
import subprocess
import sys
import threading
import time
from dataclasses import dataclass
from pathlib import Path

IS_WINDOWS = os.name == "nt"
log = logging.getLogger("pilot_runner")


# --------------------------------------------------------------------------- files

def atomic_write_text(path: Path, text: str) -> None:
    """Write a file so that a crash leaves either the old or the new version. The temporary
    name is unique to the process and thread, so two writers (the runner refreshing the report
    and a `controls` command) never write into the same temporary file. A failed write
    (including Ctrl+C) removes its temporary file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.{threading.get_ident()}.tmp")
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        for attempt in range(10):
            try:
                os.replace(tmp, path)
                return
            except PermissionError:  # Windows: a reader (antivirus, Explorer) holds the target
                time.sleep(0.2 * (attempt + 1))
        os.replace(tmp, path)
    except BaseException:
        try:
            tmp.unlink(missing_ok=True)
        except OSError:
            pass
        raise


def atomic_write_json(path: Path, data) -> None:
    atomic_write_text(path, json.dumps(data, indent=1, sort_keys=False) + "\n")


def _on_rm_error(func, path, exc_info):
    # Windows refuses to delete read-only files; clear the flag and retry once.
    try:
        os.chmod(path, stat.S_IWRITE)
        func(path)
    except OSError:
        pass


def remove_tree(path: Path, retries: int = 5) -> None:
    """Delete a folder, retrying briefly because Windows can hold files open for a moment."""
    path = Path(path)
    for attempt in range(retries):
        if not path.exists() and not path.is_symlink():
            return
        if path.is_file() or path.is_symlink():
            try:
                path.unlink()
            except OSError:
                pass
        else:
            if sys.version_info >= (3, 12):
                shutil.rmtree(path, onexc=_on_rm_error)
            else:  # pragma: no cover - 3.11
                shutil.rmtree(path, onerror=_on_rm_error)
        if not path.exists():
            return
        time.sleep(0.5 * (attempt + 1))
    if path.exists():
        raise OSError(f"could not delete {path} (a program may still have a file open there)")


def _replace_retry(src: Path, dst: Path, tries: int = 10) -> None:
    """os.replace, retrying briefly on the PermissionError Windows gives for a busy folder."""
    for attempt in range(tries):
        try:
            os.replace(src, dst)
            return
        except PermissionError:
            time.sleep(0.5 * (attempt + 1))
    os.replace(src, dst)


def aside_dir(final: Path) -> Path:
    """Where promote_dir parks the old `final` while the new one moves in."""
    final = Path(final)
    return final.with_name(final.name + ".old")


def recover_aside(final: Path) -> None:
    """Tidy up after a promote_dir that was cut short.

    If only `<final>.old` is there (a crash between the two renames), it is put back.
    If both are there, the stale `.old` is deleted; raises OSError if it cannot be."""
    final = Path(final)
    old = aside_dir(final)
    if not old.exists():
        return
    if final.exists():
        remove_tree(old)
    else:
        _replace_retry(old, final)


def promote_dir(partial: Path, final: Path) -> None:
    """Rename a finished '.partial' folder to its final name.

    An existing `final` is first renamed to `<final>.old`, and is deleted only once the new
    folder is in place. If the old folder cannot be moved aside (on Windows: a file in it is
    open), this raises and nothing is deleted. A stale `<final>.old` that cannot be deleted
    is renamed to `<final>.old.<time>` and left for the user; only if that fails too does
    this raise."""
    partial, final = Path(partial), Path(final)
    old = aside_dir(final)
    try:
        recover_aside(final)
    except OSError as exc:
        if not (final.exists() and old.exists()):
            raise
        stale = old.with_name(f"{old.name}.{time.strftime('%Y%m%d-%H%M%S')}")
        n = 1
        while stale.exists():
            stale = old.with_name(f"{old.name}.{time.strftime('%Y%m%d-%H%M%S')}-{n}")
            n += 1
        _replace_retry(old, stale)  # raises if this is refused too
        log.warning("could not delete the stale %s (%s); moved it to %s, delete it by hand",
                    old, exc, stale.name)
    if final.exists():
        _replace_retry(final, old)
    try:
        _replace_retry(partial, final)
    except OSError:
        if old.exists() and not final.exists():
            try:
                os.replace(old, final)
            except OSError:  # pragma: no cover - recover_aside puts it back next time
                pass
        raise
    try:
        remove_tree(old)
    except OSError:
        pass  # a stale .old is deleted on the next promote or at start-up


def dir_size(path: Path) -> int:
    total = 0
    for root, _dirs, files in os.walk(path):
        for f in files:
            try:
                total += os.path.getsize(os.path.join(root, f))
            except OSError:
                pass
    return total


def free_gb(path: Path) -> float:
    """Free space on the disk holding `path` (the nearest existing parent)."""
    p = Path(path).resolve()
    while not p.exists() and p.parent != p:
        p = p.parent
    return shutil.disk_usage(p).free / 1e9


# --------------------------------------------------------------------------- memory

def available_ram_gb() -> float | None:
    if IS_WINDOWS:
        import ctypes
        from ctypes import wintypes

        class MEMORYSTATUSEX(ctypes.Structure):
            _fields_ = [("dwLength", wintypes.DWORD), ("dwMemoryLoad", wintypes.DWORD),
                        ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                        ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                        ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                        ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]

        m = MEMORYSTATUSEX()
        m.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m)):
            return m.ullAvailPhys / 1e9
        return None
    try:
        with open("/proc/meminfo", encoding="ascii") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024 / 1e9
    except OSError:
        pass
    return None


# --------------------------------------------------------------------------- sleep

_ES_CONTINUOUS = 0x80000000
_ES_SYSTEM_REQUIRED = 0x00000001


def prevent_sleep(on: bool) -> bool:
    """Ask Windows not to sleep while the runner is working. No-op elsewhere.

    This stops idle sleep only. It does not stop a Windows Update restart; the
    runner is built to resume after one instead.
    """
    if not IS_WINDOWS:
        return False
    import ctypes
    flags = _ES_CONTINUOUS | (_ES_SYSTEM_REQUIRED if on else 0)
    return bool(ctypes.windll.kernel32.SetThreadExecutionState(flags))


# --------------------------------------------------------------------------- network

def network_up(hosts: list[str], timeout: float = 5.0) -> bool:
    """True when a TCP connection to port 443 of any listed host succeeds."""
    for host in hosts:
        try:
            with socket.create_connection((host, 443), timeout=timeout):
                return True
        except OSError:
            continue
    return False


# --------------------------------------------------------------------------- lock

class RunnerLock:
    """An exclusive lock on a file, held for the life of the process.

    The operating system releases it when the process ends for any reason, so a
    crash or a restart never leaves a stale lock behind.
    """

    def __init__(self, path: Path):
        self.path = Path(path)
        self._fh = None

    def acquire(self) -> bool:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        fh = open(self.path, "a+b")
        try:
            if IS_WINDOWS:
                import msvcrt
                fh.seek(0)
                msvcrt.locking(fh.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(fh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            fh.close()
            return False
        fh.seek(0)
        fh.truncate()
        fh.write(f"{os.getpid()}\n".encode())
        fh.flush()
        self._fh = fh
        return True

    def release(self) -> None:
        if self._fh is None:
            return
        try:
            if IS_WINDOWS:
                import msvcrt
                self._fh.seek(0)
                msvcrt.locking(self._fh.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                import fcntl
                fcntl.flock(self._fh.fileno(), fcntl.LOCK_UN)
        except OSError:
            pass
        self._fh.close()
        self._fh = None


# --------------------------------------------------------------------------- job objects

class _WinJob:
    """A Windows Job Object that kills its processes when closed and reports peak memory."""

    def __init__(self, memory_limit_bytes: int | None = None):
        import ctypes
        from ctypes import wintypes
        self.ctypes = ctypes
        k32 = ctypes.WinDLL("kernel32", use_last_error=True)
        self.k32 = k32
        k32.CreateJobObjectW.restype = wintypes.HANDLE
        k32.CreateJobObjectW.argtypes = [ctypes.c_void_p, wintypes.LPCWSTR]
        k32.SetInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD]
        k32.QueryInformationJobObject.argtypes = [wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p,
                                                  wintypes.DWORD, ctypes.c_void_p]
        k32.AssignProcessToJobObject.argtypes = [wintypes.HANDLE, wintypes.HANDLE]
        k32.TerminateJobObject.argtypes = [wintypes.HANDLE, wintypes.UINT]
        k32.CloseHandle.argtypes = [wintypes.HANDLE]
        k32.OpenProcess.restype = wintypes.HANDLE
        k32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]

        class IO_COUNTERS(ctypes.Structure):
            _fields_ = [(n, ctypes.c_ulonglong) for n in (
                "ReadOperationCount", "WriteOperationCount", "OtherOperationCount",
                "ReadTransferCount", "WriteTransferCount", "OtherTransferCount")]

        class BASIC(ctypes.Structure):
            _fields_ = [("PerProcessUserTimeLimit", ctypes.c_longlong),
                        ("PerJobUserTimeLimit", ctypes.c_longlong),
                        ("LimitFlags", wintypes.DWORD),
                        ("MinimumWorkingSetSize", ctypes.c_size_t),
                        ("MaximumWorkingSetSize", ctypes.c_size_t),
                        ("ActiveProcessLimit", wintypes.DWORD),
                        ("Affinity", ctypes.c_size_t),
                        ("PriorityClass", wintypes.DWORD),
                        ("SchedulingClass", wintypes.DWORD)]

        class EXTENDED(ctypes.Structure):
            _fields_ = [("BasicLimitInformation", BASIC),
                        ("IoInfo", IO_COUNTERS),
                        ("ProcessMemoryLimit", ctypes.c_size_t),
                        ("JobMemoryLimit", ctypes.c_size_t),
                        ("PeakProcessMemoryUsed", ctypes.c_size_t),
                        ("PeakJobMemoryUsed", ctypes.c_size_t)]

        self.EXTENDED = EXTENDED
        self.handle = k32.CreateJobObjectW(None, None)
        if not self.handle:
            raise OSError(ctypes.get_last_error(), "CreateJobObject failed")
        info = EXTENDED()
        info.BasicLimitInformation.LimitFlags = 0x2000  # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
        if memory_limit_bytes:
            # JOB_OBJECT_LIMIT_JOB_MEMORY: commit charge of all the job's processes together.
            # An allocation past it fails, so the tool exits instead of pushing the PC into paging.
            info.BasicLimitInformation.LimitFlags |= 0x0200
            info.JobMemoryLimit = int(memory_limit_bytes)
        if not k32.SetInformationJobObject(self.handle, 9, ctypes.byref(info), ctypes.sizeof(info)):
            raise OSError(ctypes.get_last_error(), "SetInformationJobObject failed")

    def assign(self, pid: int) -> bool:
        PROCESS_SET_QUOTA, PROCESS_TERMINATE = 0x0100, 0x0001
        h = self.k32.OpenProcess(PROCESS_SET_QUOTA | PROCESS_TERMINATE, False, pid)
        if not h:
            return False
        try:
            return bool(self.k32.AssignProcessToJobObject(self.handle, h))
        finally:
            self.k32.CloseHandle(h)

    def peak_bytes(self) -> int | None:
        info = self.EXTENDED()
        ok = self.k32.QueryInformationJobObject(self.handle, 9, self.ctypes.byref(info),
                                                self.ctypes.sizeof(info), None)
        return int(info.PeakJobMemoryUsed) if ok else None

    def terminate(self) -> None:
        self.k32.TerminateJobObject(self.handle, 1)

    def close(self) -> None:
        if self.handle:
            self.k32.CloseHandle(self.handle)
            self.handle = None


@dataclass
class RunResult:
    returncode: int
    seconds: float
    peak_ram_gb: float | None
    timed_out: bool = False
    stopped: bool = False
    killed_reason: str = ""          # set when a monitor stopped the tool (see run_tool)


class Stopped(Exception):
    """The runner was asked to stop (Ctrl+C or the stop file)."""


def run_tool(cmd: list[str], log_path: Path, *, env: dict | None = None, cwd: Path | None = None,
             timeout_s: float | None = None, stop_event: threading.Event | None = None,
             stdout_path: Path | None = None, monitor=None,
             memory_limit_gb: float | None = None) -> RunResult:
    """Run one external program, logging its output, with a timeout and a stop switch.

    stdout goes to `stdout_path` when given (for tools that write results to stdout),
    otherwise into the log together with stderr.

    `monitor(pid, memory_gb)` is called about once a second while the tool runs; memory_gb is
    the job object's peak commit on Windows, resident memory on Linux, or None. A non-empty
    return value stops the tool and is reported as `killed_reason`. `memory_limit_gb` sets a
    hard commit limit on the Windows job object (ignored elsewhere).
    """
    log_path.parent.mkdir(parents=True, exist_ok=True)
    full_env = dict(os.environ)
    if env:
        full_env.update(env)
    start = time.monotonic()
    with open(log_path, "ab") as log:
        log.write(f"\n$ {subprocess.list2cmdline(cmd)}\n".encode("utf-8", "replace"))
        log.flush()
        out_fh = open(stdout_path, "wb") if stdout_path else log
        try:
            kwargs = {}
            if IS_WINDOWS:
                kwargs["creationflags"] = subprocess.CREATE_NEW_PROCESS_GROUP
            else:
                kwargs["start_new_session"] = True
            proc = subprocess.Popen(cmd, stdout=out_fh, stderr=log, stdin=subprocess.DEVNULL,
                                    env=full_env, cwd=str(cwd) if cwd else None, **kwargs)
            job = None
            if IS_WINDOWS:
                try:
                    job = _WinJob(int(memory_limit_gb * 1e9) if memory_limit_gb else None)
                    if not job.assign(proc.pid):
                        job.close()
                        job = None
                except OSError:
                    job = None
            timed_out = stopped = False
            child_rss_kib = None
            killed_reason = ""
            try:
                while True:
                    if hasattr(os, "wait4"):
                        # Reap the child ourselves to get its own rusage (Linux, macOS).
                        status, ru = _wait4(proc, timeout=1.0)
                        if status is not None:
                            child_rss_kib = ru.ru_maxrss if ru is not None else None
                            break
                    else:
                        try:
                            proc.wait(timeout=1.0)
                            break
                        except subprocess.TimeoutExpired:
                            pass
                    if timeout_s is not None and time.monotonic() - start > timeout_s:
                        timed_out = True
                    elif stop_event is not None and stop_event.is_set():
                        stopped = True
                    elif monitor is not None:
                        killed_reason = monitor(proc.pid, _tool_memory_gb(proc.pid, job)) or ""
                    if timed_out or stopped or killed_reason:
                        _kill(proc, job)
                        break
            except BaseException:
                _kill(proc, job)
                raise
            peak = None
            if job is not None:
                pb = job.peak_bytes()
                peak = pb / 1e9 if pb else None
                job.close()
            elif child_rss_kib is not None:
                # this tool's own peak (it and the processes it waited for); KiB on Linux, bytes on macOS
                scale = 1 if sys.platform == "darwin" else 1024
                peak = child_rss_kib * scale / 1e9 if child_rss_kib else None
        finally:
            if stdout_path:
                out_fh.close()
        seconds = time.monotonic() - start
        rc = proc.returncode if proc.returncode is not None else -1
        log.write(f"[exit {rc} after {seconds:.1f}s"
                  f"{', timed out' if timed_out else ''}{', stopped' if stopped else ''}]\n".encode())
    return RunResult(rc, seconds, peak, timed_out, stopped, killed_reason)


def _tool_memory_gb(pid: int, job) -> float | None:
    if job is not None:
        pb = job.peak_bytes()
        return pb / 1e9 if pb else None
    if IS_WINDOWS:  # pragma: no cover - no job object: nothing cheap to ask
        return None
    from .ramcap import process_memory_gb
    return process_memory_gb(pid)


def _wait4(proc: subprocess.Popen, timeout: float):
    """Wait up to `timeout` s for `proc` with os.wait4. Returns (status, rusage), or (None, None)
    if it is still running. On exit, proc.returncode is set as Popen.wait would set it."""
    deadline = time.monotonic() + timeout
    delay = 0.005
    while True:
        if proc.returncode is not None:  # pragma: no cover - reaped elsewhere
            return proc.returncode, None
        try:
            pid, status, ru = os.wait4(proc.pid, os.WNOHANG)
        except ChildProcessError:  # pragma: no cover - already reaped
            proc.wait()
            return proc.returncode, None
        if pid:
            proc.returncode = os.waitstatus_to_exitcode(status)
            return status, ru
        left = deadline - time.monotonic()
        if left <= 0:
            return None, None
        time.sleep(min(delay, left))
        delay = min(delay * 2, 0.25)


def _kill(proc: subprocess.Popen, job) -> None:
    if job is not None:
        job.terminate()
    elif not IS_WINDOWS:
        import signal
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except OSError:
            pass
        try:
            proc.wait(timeout=10)
            return
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except OSError:
                pass
    else:  # pragma: no cover - Windows without a job object
        subprocess.run(["taskkill", "/F", "/T", "/PID", str(proc.pid)], capture_output=True)
    try:
        proc.wait(timeout=30)
    except subprocess.TimeoutExpired:  # pragma: no cover
        proc.kill()
