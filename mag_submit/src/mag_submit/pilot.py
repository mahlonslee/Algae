"""What the pilot produced: its jobs and runs (pilot.toml and the shortlist), the per-bin roll-up
(report/pilot_bins.tsv from `pilot_runner report`) and each bin's archived files."""

from __future__ import annotations

import csv
import os
import re
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

from .tables import read_tsv


class InputError(RuntimeError):
    pass


def _path(v: str | None, base: Path | None = None) -> Path | None:
    if not v:
        return None
    p = Path(os.path.expandvars(os.path.expanduser(v)))
    if not p.is_absolute() and base is not None:
        p = base / p
    return p


# best first; a tier not listed here is compared as it stands
TIER_RANK = {"HQ": 0, "MQ": 1, "LQ": 2, "unscored": 3, "rejected": 4}


def qc_tier(row: dict) -> str:
    """The tier a submission claims: never better than euk_qc's tier, nor than the report's.

    pilot_bins.tsv's `tier` can be raised from MQ to HQ by the report when placement found a
    nuclear 18S that euk_qc could not look for; a submission claims only what euk_qc found (the
    rRNA presence comes from its nuclear_rrna), so the raise is not taken. The report can also
    lower `tier` ([report] mix_caps_hq: a second species over 12% of the bin makes an HQ bin MQ);
    that is taken, or the deposit would claim HQ for a bin the report grades MQ.
    Tables written before the qc_tier column existed have only `tier`."""
    qc, rep = row.get("qc_tier") or "", row.get("tier") or ""
    if qc in TIER_RANK and rep in TIER_RANK:
        return qc if TIER_RANK[qc] >= TIER_RANK[rep] else rep
    return qc or rep


@dataclass
class Job:
    name: str
    runs: list[str]
    slice: str
    habitat: str
    info: dict = field(default_factory=dict)        # shortlist row (first run's for a co-assembly)
    run_rows: dict = field(default_factory=dict)    # run -> shortlist row (may be empty)
    habitats: list = field(default_factory=list)    # every run's habitat (a co-assembly may mix them)

    @property
    def coassembly(self) -> bool:
        return len(self.runs) > 1 or self.name.startswith("co_")


@dataclass
class Pilot:
    data: Path
    report: Path
    shortlist: Path | None
    jobs: dict[str, Job]

    @property
    def results(self) -> Path:
        return self.data / "results"

    def bins(self) -> list[dict]:
        f = self.report / "pilot_bins.tsv"
        rows = read_tsv(f)
        if not f.is_file():
            raise InputError(f"{f} not found: run `python -m pilot_runner report --config pilot.toml` first")
        return rows


def load_pilot(pilot_toml: Path | None, data: Path | None = None, shortlist: Path | None = None,
               report: Path | None = None) -> Pilot:
    raw: dict = {}
    base = None
    if pilot_toml:
        if not pilot_toml.is_file():
            raise InputError(f"pilot config {pilot_toml} not found")
        with open(pilot_toml, "rb") as fh:
            raw = tomllib.load(fh)
        base = pilot_toml.parent
    paths = raw.get("paths", {})
    data = data or _path(paths.get("data"), base)
    if not data:
        raise InputError("the pilot's data folder is not known: set [paths] pilot_config or [paths] data")
    shortlist = shortlist or _path(paths.get("shortlist"), base)
    report = report or _path(raw.get("report", {}).get("out"), base) or data / "report"
    rows = []
    if shortlist:
        if not shortlist.is_file():
            raise InputError(f"shortlist {shortlist} not found")
        with open(shortlist, encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.DictReader(fh))
    by_acc = {r["acc"].strip(): r for r in rows if r.get("acc")}
    jobs: dict[str, Job] = {}
    for r in rows:
        acc = r["acc"].strip()
        jobs[acc] = Job(acc, [acc], r.get("slice", ""), (r.get("habitat") or "").strip(), r, {acc: r})
    for co in raw.get("coassembly", []):
        accs = [a.strip() for a in co.get("runs", [])]
        name = "co_" + re.sub(r"[^A-Za-z0-9_.-]", "_", str(co.get("name", "")))
        rr = {a: by_acc.get(a, {}) for a in accs}
        habs = sorted({(x.get("habitat") or "").strip() for x in rr.values() if x.get("habitat")})
        first = next((x for x in rr.values() if x), {})
        # runs from different habitats: no habitat, so nothing is guessed from one of them
        jobs[name] = Job(name, accs, "coassembly", habs[0] if len(habs) == 1 else "", first, rr,
                         habitats=habs)
    return Pilot(data, report, shortlist, jobs)


def job_for(pilot: Pilot, name: str, row: dict) -> Job:
    """The job of a pilot_bins.tsv row; a job unknown to the config (for example a co-assembly
    removed since) is rebuilt from the row, with its name as the only run when it is one."""
    if name in pilot.jobs:
        return pilot.jobs[name]
    runs = [name] if re.match(r"^[SED]RR\d+$", name) else []
    return Job(name, runs, row.get("slice", ""), row.get("habitat", ""), {}, {})


@dataclass
class BinFiles:
    nuclear: Path | None
    plastid: Path | None
    mitochondrion: Path | None
    paired_plastid: Path | None
    paired_mitochondrion: Path | None
    qc: dict
    placement: dict

    def missing(self) -> bool:
        return self.nuclear is None


def _first(*cands: Path) -> Path | None:
    for c in cands:
        for p in (c, c.with_name(c.name + ".gz")):
            if p.is_file():
                return p
    return None


def bin_files(pilot: Pilot, job: str, bin_name: str) -> BinFiles:
    root = pilot.results / job
    eq = root / "qc" / "euk_qc"
    org = root / "qc" / "organelles"
    qc = {r.get("bin", ""): r for r in read_tsv(eq / "summary.tsv")}.get(bin_name, {})
    pl = {r.get("bin", ""): r for r in read_tsv(root / "placement" / "bins.tsv")}.get(bin_name, {})
    return BinFiles(
        _first(eq / f"{bin_name}.nuclear.fa"),
        _first(eq / f"{bin_name}.plastid.fa"),
        _first(eq / f"{bin_name}.mitochondrion.fa"),
        _first(org / f"{bin_name}.paired_plastid.fa"),
        _first(org / f"{bin_name}.paired_mitochondrion.fa"),
        qc, pl,
    )
