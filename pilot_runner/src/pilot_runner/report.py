"""pilot_summary.tsv: one row per job, rewritten from the state files after every job."""

from __future__ import annotations

import csv
import io
import logging

from .config import Config
from .state import STAGES, StateStore
from .system import atomic_write_text

log = logging.getLogger("pilot_runner")

COLUMNS = ["rank", "job", "slice", "runs", "status", "failed_step", "error", "fetch_mode", "fastq_gb",
           "bins", "euk_candidates", "HQ", "MQ", "LQ", "unscored", "rejected", "placed_bins",
           "assemble_h", "assemble_peak_ram_gb", "read_cap_gbp", "bin_h", "bin_peak_ram_gb", "total_h",
           "dominant_genus", "habitat", "results", "updated"]


def job_row(job, st: dict) -> dict:
    s = st["stages"]
    facts = {k: (s[k].get("facts") or {}) for k in STAGES}
    tiers = facts["qc"].get("tiers") or {}
    failed = next((k for k in STAGES if s[k]["status"] == "failed"), "")
    total = sum(s[k].get("seconds") or 0 for k in STAGES)

    def hours(k):
        v = s[k].get("seconds")
        return f"{v / 3600:.2f}" if v else ""
    return {
        "rank": job.rank, "job": job.name, "slice": job.slice,
        "runs": ",".join(r.acc for r in job.runs), "status": st["status"], "failed_step": failed,
        "error": (st.get("error") or "")[:300].replace("\t", " ").replace("\n", " "),
        "fetch_mode": ",".join(sorted({r.get("mode", "") for r in facts["fetch"].get("runs", [])})),
        "fastq_gb": facts["fetch"].get("fastq_gb", ""),
        "bins": facts["bin"].get("bins", ""),
        "euk_candidates": facts["qc"].get("candidates", ""),
        "HQ": tiers.get("HQ", "" if not tiers else 0), "MQ": tiers.get("MQ", "" if not tiers else 0),
        "LQ": tiers.get("LQ", "" if not tiers else 0),
        # "unscored": passed the eukaryote checks but no marker set was configured to grade
        # completeness (no [commands] markers), so it has no HQ/MQ/LQ tier. Still placed.
        "unscored": tiers.get("unscored", "" if not tiers else 0),
        "rejected": tiers.get("rejected", "" if not tiers else 0),
        "placed_bins": facts["place"].get("placed_bins", ""),
        "assemble_h": hours("assemble"), "assemble_peak_ram_gb": facts["assemble"].get("peak_ram_gb") or "",
        # the read cap the assembly actually used; below [run] cap_gbp when the memory cap lowered it
        "read_cap_gbp": facts["assemble"].get("read_cap_gbp") or "",
        "bin_h": hours("bin"), "bin_peak_ram_gb": facts["bin"].get("peak_ram_gb") or "",
        "total_h": f"{total / 3600:.2f}" if total else "",
        "dominant_genus": job.info.get("dominant_genus", ""), "habitat": job.info.get("habitat", ""),
        "results": facts["archive"].get("results", ""),
        "updated": st.get("updated", ""),
    }


def write_summary(cfg: Config, jobs, store: StateStore, refresh_report: bool = True) -> None:
    buf = io.StringIO()
    w = csv.DictWriter(buf, COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    for job in jobs:
        w.writerow(job_row(job, store.load(job.name)))
    try:
        atomic_write_text(cfg.data / "pilot_summary.tsv", buf.getvalue())
    except OSError as exc:  # e.g. the file is open in Excel, which locks it on Windows
        log.warning("could not update pilot_summary.tsv (%s); it will be rewritten after the next job", exc)
    if refresh_report and cfg.raw["report"]["after_each_job"]:
        try:
            from .results import write_report
            write_report(cfg, jobs, store)
        except Exception as exc:  # the report must never stop the batch
            log.warning("could not update the results report (%s); run 'pilot_runner report' to see why", exc)
