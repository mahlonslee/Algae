"""Keep the assembler under [run] max_ram_gb.

bm-graph's own --max-ram-gb is advisory. It sizes some buffers and switches k >= 31 to
partitioned compaction, but nothing bounds its tables. On a complex sample the commit went to
61 GB at k=21 and 105 GB at k=31 (biocrust SRR10948661, batch 1, 10 Gbp), and still to 53 GB
at k=31 with the read cap at 6.25 Gbp, against a 46 GB cap. So the runner keeps the cap
itself, in three layers:

1. Read cap from sample complexity. bm-graph logs its first k-mer count early:
   "[table k=19] distinct D solid S", 6 to 16 minutes into a 10 Gbp run, long before the
   k=21 and k=31 tables. Peak memory is predicted from S and the bases loaded (`RamModel`). If the
   prediction is above the target (max_ram_gb x ram_target_fraction), the run is stopped at
   once and restarted with the largest read cap predicted to fit. The count is saved in
   <data>/logs/<job>/ram_probe.json, so a later attempt starts at the right cap directly.
2. A watchdog on the running assembler: its own "[mem]" lines and, where the platform
   reports it, the process's memory. Above max_ram_gb it is stopped and restarted lower.
3. On Windows, a hard limit on the job object (JobMemoryLimit = max_ram_gb). An allocation
   past it fails and the assembler exits; the runner treats that like layer 2.

The model was fitted on the six assemblies run so far on the PC (batch 0 and batch 1, 12
threads; the biocrust at 10 and at 6.25 Gbp); see research/fixes/ram-cap/README.md and
research/fixes/ram-cap-refit/README.md.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path

K19 = re.compile(r"\[table k=19\] distinct (\d+) solid (\d+)")
LOADED = re.compile(r"loaded (\d+) reads, (\d+) bp")
MEM = re.compile(r"\[mem\] (.*?) peak ([\d.]+) GB \| now rss ([\d.]+) footprint ([\d.]+) \| max footprint ([\d.]+) GB")
OOM = re.compile(r"memory allocation of \d+ bytes failed|out of memory|cannot allocate memory", re.I)


@dataclass
class RamModel:
    """Predicted peak commit (GB) of one bm-graph run.

    peak = max(floor_per_gbp x Gbp, per_gbp x Gbp + per_bsolid x S + per_bsolid_sq x S^2),
    S = solid k=19 k-mers in billions

    The floor is the tables bm-graph sizes from the read count (about 27 GB at 10 Gbp on every
    low-complexity run). Above it, memory grows faster than the solid k-mers: the k=21 unitigs
    (20 million in the soil, 200 million in the biocrust) become the next k's input, and the
    biocrust's peak came at the k=31 table. Fitted (2026-12-15) on Nannochloropsis, the soil and
    the biocrust at 6.25 Gbp; the biocrust at 10 Gbp (105 GB, run stopped at k=49) is under it.
    """
    per_gbp: float = 1.9
    per_bsolid: float = 0.0
    per_bsolid_sq: float = 43.6
    floor_per_gbp: float = 2.75
    exponent: float = 0.95      # solid k-mers ~ bases ** exponent when the read cap comes down
                                # (biocrust: 1.517 billion at 10 Gbp, 0.971 at 6.25 -> 0.95)

    def predict(self, gbp: float, solid: float) -> float:
        b = solid / 1e9
        return max(self.floor_per_gbp * gbp,
                   self.per_gbp * gbp + self.per_bsolid * b + self.per_bsolid_sq * b * b)

    def solid_at(self, solid0: float, gbp0: float, gbp1: float) -> float:
        if gbp0 <= 0:
            return solid0
        # Above the depth the count was taken at, assume solid k-mers grow as fast as the bases
        # (the cautious side); below it, more slowly than the bases fall.
        return solid0 * (gbp1 / gbp0) ** (1.0 if gbp1 > gbp0 else self.exponent)

    def cap_for(self, target_gb: float, solid0: float, gbp0: float, *, scale: float = 1.0,
                step: float = 0.25, max_gbp: float | None = None) -> float:
        """Largest read cap (Gbp, multiple of step, at most gbp0) predicted to fit target_gb.

        scale > 1 inflates the prediction for a sample that already used more than predicted.
        Returns 0 when nothing down to one step fits.

        max_gbp replaces gbp0 as the ceiling: the job's own read cap, which can be above or
        below the depth the count was taken at (a job first run at a low cap and then given
        more reads). It is returned as it is when it fits, whether or not it is a multiple of step."""
        if max_gbp is not None:
            if scale * self.predict(max_gbp, self.solid_at(solid0, gbp0, max_gbp)) <= target_gb:
                return max_gbp
            n = int(max_gbp / step + 1e-9)
        else:
            n = int(gbp0 / step + 1e-9)
        for i in range(n, 0, -1):
            g = i * step
            if scale * self.predict(g, self.solid_at(solid0, gbp0, g)) <= target_gb:
                return g
        return 0.0


def model_from(run: dict) -> RamModel:
    return RamModel(per_gbp=float(run["ram_gb_per_gbp"]), per_bsolid=float(run["ram_gb_per_billion_solid"]),
                    per_bsolid_sq=float(run["ram_gb_per_billion_solid_sq"]),
                    floor_per_gbp=float(run["ram_floor_gb_per_gbp"]),
                    exponent=float(run["solid_kmer_exponent"]))


@dataclass
class AssemblyWatch:
    """Called by run_tool about once a second while bm-graph runs; returns a reason to stop it.

    Reads the new part of the step log on every call. Reasons:
      "complexity"  the k=19 count predicts a peak above target_gb at this read cap
      "over"        the assembler (its own [mem] line, or the process) went above hard_gb
    """
    log_path: Path
    offset: int
    model: RamModel
    target_gb: float
    hard_gb: float
    cap_gbp: float
    min_cap_gbp: float
    scale: float = 1.0
    loaded_gbp: float | None = None
    solid: int | None = None
    distinct: int | None = None
    predicted_gb: float | None = None
    observed_gb: float = 0.0
    reason: str = ""
    detail: str = ""
    oom_seen: bool = False
    _buf: str = field(default="", repr=False)

    def _read(self) -> None:
        try:
            with open(self.log_path, "rb") as fh:
                fh.seek(self.offset)
                data = fh.read()
        except OSError:
            return
        if not data:
            return
        self.offset += len(data)
        text = self._buf + data.decode("utf-8", "replace").replace("\r", "")
        lines = text.split("\n")
        self._buf = lines.pop()          # an unfinished last line waits for the next call
        for line in lines:
            self._line(line)

    def finish(self) -> None:
        """Read what is left after the assembler exited."""
        self._read()
        if self._buf:
            self._line(self._buf)
            self._buf = ""

    def _line(self, line: str) -> None:
        m = LOADED.search(line)
        if m:
            self.loaded_gbp = int(m.group(2)) / 1e9
            return
        m = K19.search(line)
        if m and self.solid is None:
            self.distinct, self.solid = int(m.group(1)), int(m.group(2))
            gbp = self.loaded_gbp or self.cap_gbp
            self.predicted_gb = round(self.scale * self.model.predict(gbp, self.solid), 1)
            # Stop only when the read cap can still come down. bm-graph loads a few bp past
            # --max-bases (10000000066 bp at a 10 Gbp cap), so the cap is what is compared with
            # the floor, not the bases loaded; and a sample with no more reads than the floor
            # would load them all again. At the floor the watchdog and the hard limit hold the cap.
            can_lower = (self.cap_gbp > self.min_cap_gbp + 1e-9
                         and gbp > self.min_cap_gbp * 1.001)
            if self.predicted_gb > self.target_gb and can_lower and not self.reason:
                self.reason = "complexity"
                self.detail = (f"k=19 solid k-mers {self.solid / 1e9:.2f} billion at {gbp:.2f} Gbp predict "
                               f"a peak of {self.predicted_gb:.1f} GB (target {self.target_gb:.1f} GB)")
            return
        m = MEM.search(line)
        if m:
            seen = max(float(m.group(4)), float(m.group(5)))   # commit now, and its maximum so far
            self._seen(seen, f"bm-graph reports {seen:.1f} GB at '{m.group(1)}'")
            return
        if OOM.search(line):
            self.oom_seen = True

    def _seen(self, gb: float, what: str) -> None:
        self.observed_gb = max(self.observed_gb, gb)
        if gb > self.hard_gb and not self.reason:
            self.reason = "over"
            self.detail = f"{what}, above the {self.hard_gb:.0f} GB cap"

    def __call__(self, pid: int | None = None, process_gb: float | None = None) -> str | None:
        self._read()
        if process_gb is not None:
            self._seen(process_gb, f"the assembler's memory reached {process_gb:.1f} GB")
        return self.reason or None


def process_memory_gb(pid: int) -> float | None:
    """Resident memory of one process where the platform tells us cheaply (Linux); else None.

    On Windows the job object's peak commit is used instead (system.run_tool)."""
    try:
        with open(f"/proc/{pid}/status", encoding="ascii") as fh:
            for line in fh:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1]) * 1024 / 1e9
    except (OSError, ValueError, IndexError):
        return None
    return None


# ---------------------------------------------------------------- remembered complexity

def probe_path(logs_dir: Path, job_name: str) -> Path:
    return logs_dir / job_name / "ram_probe.json"


def load_probe(path: Path) -> dict | None:
    try:
        d = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(d, dict) or not d.get("solid_k19") or not d.get("at_gbp"):
        return None
    return d


def save_probe(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=1), encoding="utf-8")
