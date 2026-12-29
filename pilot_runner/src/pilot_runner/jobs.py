"""Jobs: what to assemble. One shortlist row is one job; a co-assembly set is one job of several runs."""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path

from .config import Config, ConfigError
from .readcap import job_cap

ACC_RE = re.compile(r"^[SDE]RR\d+$")


@dataclass
class Run:
    acc: str
    gbp_total: float | None = None     # None: size unknown (co-assembly extras not in the shortlist)
    layout: str = "PAIRED"
    cap_gbp: float = 10.0              # this run's share of the job's read cap
    habitat: str = ""                  # shortlist habitat, which picks host genomes to screen


@dataclass
class Job:
    name: str
    runs: list[Run]
    rank: int = 0
    slice: str = ""
    info: dict = field(default_factory=dict)

    @property
    def is_coassembly(self) -> bool:
        return len(self.runs) > 1 or self.name.startswith("co_")

    @property
    def cap_gbp(self) -> float:
        return sum(r.cap_gbp for r in self.runs)


def read_shortlist(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if rows and "acc" not in rows[0]:
        raise ConfigError(f"{path}: no 'acc' column; is this the pilot shortlist?")
    return rows


def _float(v) -> float | None:
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def build_jobs(cfg: Config) -> list[Job]:
    rows = read_shortlist(cfg.path("shortlist"))
    by_acc = {r["acc"].strip(): r for r in rows}
    jobs: list[Job] = []
    for r in sorted(rows, key=lambda r: int(r.get("rank") or 10**9)):
        acc = r["acc"].strip()
        if not ACC_RE.match(acc):
            raise ConfigError(f"shortlist: bad accession {acc!r}")
        cap = job_cap(cfg.run, acc, r, slice_name=r.get("slice") or "")     # this job's own read cap
        run = Run(acc, _float(r.get("gbp_total")), (r.get("librarylayout") or "PAIRED").upper(), cap.gbp,
                  (r.get("habitat") or "").strip())
        info = {k: r.get(k, "") for k in ("organism", "habitat", "dominant_genus", "dominant_class",
                                          "assumed_genome_mb", "est_cov_10gbp", "bioproject")}
        info.update(cap_source=cap.source, cap_note=cap.note)
        jobs.append(Job(acc, [run], int(r.get("rank") or 0), r.get("slice", ""), info))
    for i, co in enumerate(cfg.raw["coassembly"]):
        accs = [a.strip() for a in co["runs"]]
        bad = [a for a in accs if not ACC_RE.match(a)]
        if bad:
            raise ConfigError(f"coassembly {co['name']}: bad accession(s) {bad}")
        name = "co_" + re.sub(r"[^A-Za-z0-9_.-]", "_", str(co["name"]))
        cap = job_cap(cfg.run, name, coassembly=True)       # [run.job_cap_gbp] or the global cap
        share = cap.gbp / len(accs)
        runs = []
        for a in accs:
            row = by_acc.get(a, {})
            runs.append(Run(a, _float(row.get("gbp_total")),
                            (row.get("librarylayout") or "PAIRED").upper(), share,
                            (row.get("habitat") or "").strip()))
        jobs.append(Job(name, runs, 100000 + i, "coassembly",
                        {"runs": ",".join(accs), "cap_source": cap.source, "cap_note": cap.note}))
    unknown = set(cfg.run.get("job_cap_gbp") or {}) - {j.name for j in jobs}
    if unknown:
        raise ConfigError("[run.job_cap_gbp]: not in the shortlist or co-assembly sets: "
                          + ", ".join(sorted(unknown)))
    unknown = set(cfg.run.get("adapter_trim_jobs") or []) - {j.name for j in jobs}
    if unknown:
        raise ConfigError("[run] adapter_trim_jobs: not in the shortlist or co-assembly sets: "
                          + ", ".join(sorted(unknown)))
    # Each job owns a state file and folders named after it; Windows disks ignore case and
    # drop trailing dots and spaces, and '<job>.old' / '<job>.partial' are the runner's own.
    seen: dict[str, str] = {}
    for j in jobs:
        if j.name != j.name.rstrip(". "):
            raise ConfigError(f"job name {j.name!r} ends in a dot or space, which Windows drops: "
                              "rename the co-assembly set")
        if j.name.lower().endswith((".old", ".partial")):
            raise ConfigError(f"job name {j.name!r} ends in '.old' or '.partial', which the runner "
                              "uses for its own folders: rename the co-assembly set")
        key = j.name.rstrip(". ").lower()
        if key in seen:
            raise ConfigError(f"two jobs would share the name {j.name!r} (also {seen[key]!r}; names are "
                              "compared ignoring case): remove the duplicate shortlist row or rename "
                              "the co-assembly set")
        seen[key] = j.name
    return jobs


def host_names(cfg: Config, job: Job) -> list[str]:
    """Host genomes to screen this job's bins against: [host] default, plus those
    for the habitat of any of its runs, plus those named for the job itself or, for a
    co-assembly, for any of its runs' accessions."""
    h = cfg.raw["host"]
    names = list(h["default"])
    for run in job.runs:
        names += h["by_habitat"].get(run.habitat, [])
        if run.acc != job.name:  # a co-assembly: [host.by_job] is keyed by run accession
            names += h["by_job"].get(run.acc, [])
    names += h["by_job"].get(job.name, [])
    return list(dict.fromkeys(names))


def select_jobs(jobs: list[Job], cfg: Config, only: list[str] | None = None,
                slices: list[str] | None = None, limit: int | None = None,
                no_coassembly: bool = False) -> list[Job]:
    out = jobs
    if only:
        want = set(only)
        unknown = want - {j.name for j in jobs}
        if unknown:
            raise ConfigError(f"not in the shortlist or co-assembly sets: {', '.join(sorted(unknown))}")
        out = [j for j in out if j.name in want]
    slices = slices or cfg.run.get("include_slices") or []
    if slices:
        out = [j for j in out if any(j.slice.startswith(s) for s in slices)]
    if no_coassembly:
        out = [j for j in out if j.slice != "coassembly"]
    if limit is not None:
        out = out[:limit]
    return out
