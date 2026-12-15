"""A read cap for each job.

[run] cap_gbp is one ceiling for every job. Most of the best candidates do not need it: a
hot-spring run with 400x of its alga in the first 10 Gbp gives the same genome from 1 Gbp, in
about a quarter of the time (research/scale-forecast/ranked/README.md). So each job gets its
own cap, the first of these that applies, and never more than [run] cap_gbp:

1. [run.job_cap_gbp] <job> = Gbp in pilot.toml: the cap for that job, as written.
2. A positive `cap_gbp` column in the shortlist row (a batch list can carry its own caps).
3. The depth target: with [run] target_cov > 0, the Gbp expected to give that coverage of the
   job's dominant alga, from the shortlist's own estimate (`est_cov_10gbp`, which is the
   coverage at `gbp_used` Gbp). Never below depth_min_gbp, rounded up to a quarter Gbp. Not
   for co-assemblies, for slices in depth_target_skip_slices, or for rows with no estimate.
4. Otherwise [run] cap_gbp, as before.

The cap is set when the job list is built, so the download (fewer reads are streamed, and the
disk estimate shrinks) and the assembler's --max-bases both follow it. The memory cap
(ramcap.py) then works from the job's cap in place of the global one: it can still lower it,
and its min_cap_gbp floor never raises a job above its own cap.

The estimate is only as good as the shortlist's. STAT names the nearest reference, so it can
be wrong in both directions; the depth target leaves a wide margin (40x asked for, where 25x
gave a 95% complete genome) but a job that comes back thin can be given more reads with
[run.job_cap_gbp] and `reset --from fetch`.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

STEP_GBP = 0.25          # the memory model (ramcap.RamModel.cap_for) chooses caps in these steps


@dataclass(frozen=True)
class Cap:
    gbp: float
    source: str          # "global", "job_cap_gbp", "shortlist", "depth_target"
    note: str = ""       # one line for `plan`, the log and the step facts


def _num(v) -> float | None:
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def cov_per_gbp(row: dict) -> float | None:
    """Estimated coverage of the dominant alga per Gbp read, from a shortlist row.

    est_cov_10gbp is the coverage at gbp_used Gbp (the run's size, at most 10)."""
    cov = _num(row.get("est_cov_10gbp"))
    if cov is None or cov <= 0:
        return None
    used = _num(row.get("gbp_used"))
    if used is None or used <= 0:
        total = _num(row.get("gbp_total"))
        used = min(total, 10.0) if total and total > 0 else 10.0
    return cov / used


def depth_cap_gbp(target_cov: float, per_gbp: float, min_gbp: float) -> float:
    """Gbp for target_cov at per_gbp coverage per Gbp: at least min_gbp, rounded up to a step."""
    want = max(float(min_gbp), target_cov / per_gbp)
    return math.ceil(want / STEP_GBP - 1e-9) * STEP_GBP


def job_cap(run_cfg: dict, name: str, row: dict | None = None, *, slice_name: str = "",
            coassembly: bool = False) -> Cap:
    """The read cap of one job (Gbp, for all its runs together) and where it came from."""
    ceiling = float(run_cfg["cap_gbp"])

    def explicit(value: float, source: str, where: str) -> Cap:
        if value > ceiling:
            return Cap(ceiling, source, f"{where} asks for {value:g} Gbp; held at [run] cap_gbp {ceiling:g}")
        return Cap(value, source, f"{where}: {value:g} Gbp")

    override = (run_cfg.get("job_cap_gbp") or {}).get(name)
    if override is not None:
        return explicit(float(override), "job_cap_gbp", "[run.job_cap_gbp]")
    row = row or {}
    listed = _num(row.get("cap_gbp"))
    if listed is not None and listed > 0 and not coassembly:
        return explicit(listed, "shortlist", "shortlist cap_gbp")
    target = float(run_cfg.get("target_cov") or 0)
    if target > 0 and not coassembly:
        if any(slice_name.startswith(s) for s in run_cfg.get("depth_target_skip_slices") or [] if s):
            return Cap(ceiling, "global", f"slice {slice_name} is left at the full cap")
        per = cov_per_gbp(row)
        if per is not None:
            want = depth_cap_gbp(target, per, float(run_cfg.get("depth_min_gbp") or 0))
            if want < ceiling:
                return Cap(want, "depth_target",
                           f"{target:g}x of {row.get('dominant_genus') or 'the dominant alga'} "
                           f"at an estimated {per:.1f}x per Gbp")
            return Cap(ceiling, "global", f"{target:g}x needs {want:g} Gbp or more; full cap")
        return Cap(ceiling, "global", "no coverage estimate in the shortlist; full cap")
    return Cap(ceiling, "global", "")
