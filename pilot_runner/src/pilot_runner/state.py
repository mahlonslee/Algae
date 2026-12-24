"""Per-job state on disk, written atomically after every change.

One JSON file per job under <data>/state/. A crash, a power cut or a Windows Update
restart leaves each file either at its previous or its new version, never half
written. On start-up any step still marked "running" was interrupted, and is reset to
"pending" so it runs again from the beginning of that step.
"""

from __future__ import annotations

import json
import os
import threading
import time
from datetime import datetime, timezone
from pathlib import Path

from .system import atomic_write_json

STAGES = ["fetch", "assemble", "bin", "qc", "place", "archive"]

# The folders each step reads. If one has gone missing (deleted scratch, a new disk),
# the step that made it is run again first.
INPUTS = {
    "fetch": [],
    "assemble": ["fetch"],
    "bin": ["assemble"],
    "qc": ["bin"],
    "place": ["bin", "qc"],
    "archive": ["bin", "qc", "place"],
}

TERMINAL = ("done", "failed", "skipped")


def now() -> str:
    return datetime.now(timezone.utc).astimezone().isoformat(timespec="seconds")


def new_state(job: str) -> dict:
    return {
        "job": job,
        "status": "pending",
        "error": "",
        "updated": now(),
        "stages": {s: {"status": "pending", "attempts": 0} for s in STAGES},
        "history": [],
    }


def _read_text(path: Path) -> str:
    """Read a state file that another process may be replacing at this moment.

    A worker writes its job's state while the supervisor, `status` or the report reads it. On
    Windows, opening a file in the instant it is being replaced is refused (access denied); the
    replace takes well under a millisecond, so a few tries always get through. The file is
    never treated as damaged for this: only unreadable content is.
    """
    for attempt in range(20):
        try:
            return path.read_text(encoding="utf-8")
        except PermissionError:
            time.sleep(0.05 * (attempt + 1))
    return path.read_text(encoding="utf-8")


class StateStore:
    def __init__(self, folder: Path):
        self.folder = Path(folder)
        self.folder.mkdir(parents=True, exist_ok=True)
        self._lock = threading.RLock()

    def path(self, job: str) -> Path:
        return self.folder / f"{job}.json"

    def load(self, job: str) -> dict:
        with self._lock:
            p = self.path(job)
            if not p.exists():
                return new_state(job)
            try:
                st = json.loads(_read_text(p))
            except (ValueError, UnicodeDecodeError):
                # Should not happen (writes are atomic), but never let one bad file stop the batch.
                bad = p.with_name(p.name + f".corrupt-{int(time.time())}")
                os.replace(p, bad)
                st = new_state(job)
                st["history"].append(f"{now()} state file was unreadable; moved to {bad.name}, starting over")
                atomic_write_json(p, st)
                return st
            for s in STAGES:  # tolerate state files from an older version
                st["stages"].setdefault(s, {"status": "pending", "attempts": 0})
            return st

    def save(self, st: dict) -> None:
        with self._lock:
            st["updated"] = now()
            atomic_write_json(self.path(st["job"]), st)

    def update(self, job: str, fn) -> dict:
        with self._lock:
            st = self.load(job)
            fn(st)
            self.save(st)
            return st

    def note(self, job: str, text: str) -> None:
        def f(st):
            st["history"].append(f"{now()} {text}")
            del st["history"][:-200]
        self.update(job, f)

    # ---- transitions
    def recover(self, job: str) -> bool:
        """Reset steps left 'running' by a crash or restart. True if anything changed."""
        changed = False

        def f(st):
            nonlocal changed
            for s in STAGES:
                if st["stages"][s]["status"] == "running":
                    st["stages"][s]["status"] = "pending"
                    st["history"].append(f"{now()} {s}: interrupted, will run again")
                    changed = True
            if st["status"] == "running":
                st["status"] = "pending"
                changed = True
        if self.path(job).exists():
            self.update(job, f)
        return changed

    def reset_from(self, job: str, stage: str, reason: str) -> None:
        """Mark `stage` and every later step as pending."""
        i = STAGES.index(stage)

        def f(st):
            for s in STAGES[i:]:
                if st["stages"][s]["status"] != "pending":
                    st["stages"][s]["status"] = "pending"
            st["stages"][stage]["error"] = ""
            if st["status"] in ("failed", "done", "skipped"):
                st["status"] = "pending"
                st["error"] = ""
            st["history"].append(f"{now()} reset from {stage}: {reason}")
        self.update(job, f)

    def retry_failed(self, job: str) -> bool:
        st = self.load(job)
        if st["status"] != "failed":
            return False
        for s in STAGES:
            if st["stages"][s]["status"] == "failed":
                self.reset_from(job, s, "retry requested")
                return True
        self.update(job, lambda st: st.update(status="pending", error=""))
        return True
