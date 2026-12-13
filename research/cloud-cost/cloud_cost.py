"""Price the pilot on rented machines alongside the PC, per batch and in total.

Reads the per-job forecast (research/pilot-estimate/pilot_estimate.csv) and the batch plan
(research/pilot-batches/batches.py), and for each machine below and each way of splitting the
work between the cloud and the PC prints machine-hours, dollars and calendar days.

    python research/cloud-cost/cloud_cost.py              # totals by configuration and machine
    python research/cloud-cost/cloud_cost.py --batches    # plus every batch, per machine

Prices were looked up on 2026-12-13 (sources in README.md) and change often; spot prices
change hourly. Speed factors are assumptions until a timed cloud run replaces them.
Pure standard library.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent / "pilot-batches"))
sys.path.insert(0, str(HERE.parent / "pilot-estimate"))
import batches as bt  # noqa: E402
import estimate as est  # noqa: E402

EUR_USD = 1.15            # assumed exchange rate for Hetzner's euro prices
PC_HOURS_PER_DAY = 6.0
PC_KW = 0.30              # Threadripper workstation under full load, assumed
KWH_USD = 0.30            # assumed electricity price
CLOUD_FETCH_H = 0.25      # per job in the cloud: prefetch from the SRA bucket + fasterq-dump
SPOT_REDO = 1.15          # spot: interrupted steps are redone (10-20% interruption rates)
SETUP_H = {"assembly": 2.0, "full": 10.0}   # machine hours to install tools / build databases once
DB_GB = 120               # databases a full-pipeline cloud machine needs on its disk
SCRATCH_GB = 250          # scratch disk per cloud machine

# name, provider, cores/threads, RAM GiB, speed (cloud job hours / PC job hours),
# $/h on-demand, $/h spot (None = no spot), disk $/GB-month (0 = included), egress $/GB, free GB/month, one-off fee $
MACHINES = [
    ("AWS c7a.8xlarge", "AWS", "32 cores", 64, 0.60, 1.642, 0.64, 0.08, 0.09, 100, 0),
    ("AWS m7a.8xlarge", "AWS", "32 cores", 128, 0.60, 1.855, 0.74, 0.08, 0.09, 100, 0),
    ("AWS c7a.16xlarge", "AWS", "64 cores", 128, 0.40, 3.285, 1.05, 0.08, 0.09, 100, 0),
    ("GCP c3d-standard-30", "Google", "15 cores / 30 threads", 120, 0.95, 1.362, 0.328, 0.10, 0.12, 0, 0),
    ("GCP c3d-highmem-30", "Google", "15 cores / 30 threads", 240, 0.95, 1.837, 0.441, 0.10, 0.12, 0, 0),
    ("Hetzner AX102 (dedicated)", "Hetzner", "16 cores / 32 threads", 128, 0.85, 0.415 * EUR_USD, None, 0, 0, 1e9,
     129 * EUR_USD),
]
# Hetzner bills the AX102 by the hour up to EUR 257.30 a month (620 h), more than any configuration here uses.


def load_jobs():
    with open(bt.ESTIMATE, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    with open(est.SHORTLIST, newline="", encoding="utf-8-sig") as fh:
        shortlist = {r["acc"]: r for r in csv.DictReader(fh)}
    by_rank = {int(r["rank"]): r for r in rows}
    by_job = {r["job"]: r for r in rows}
    out = []
    for bid, title, ranks, extra, _gate in bt.BATCHES:
        js = [by_rank[k] for k in sorted(ranks)] + [by_job[j] for j in extra]
        cap = bt.REDUCED_CAP.get(bid)
        if cap:
            js = [{**j, **{k: v for k, v in bt.reduced(j, shortlist, cap).items() if not k.startswith("_")}} for j in js]
        js = [j for j in js if "single-end" not in j["flag"]]
        out.append((bid, title, [{k: (float(v) if k in NUM else v) for k, v in j.items()} for j in js]))
    return out


NUM = {"job_h", "assemble_h", "graph_gb", "results_gb", "download_gb", "fetch_h", "peak_ram_gb"}


def cloud_hours(jobs, speed, part):
    """Machine hours for these jobs: part 'assembly' (assembly only) or 'full' (whole job)."""
    key = "assemble_h" if part == "assembly" else "job_h"
    return sum(j[key] * speed + CLOUD_FETCH_H for j in jobs)


def pc_hours(jobs, part):
    if part == "none":
        return 0.0
    if part == "after":                      # PC bins, QCs and places what the cloud assembled
        return sum(j["job_h"] - j["assemble_h"] for j in jobs)
    return sum(j["job_h"] for j in jobs) + (jobs[0]["fetch_h"] if jobs else 0)


def price(m, hours, egress_gb, spot, part="assembly"):
    name, _p, _c, _ram, _s, od, sp, disk, eg, free, fee = m
    rate = (sp if spot else od)
    h = hours * (SPOT_REDO if spot else 1.0)
    disk_gb = SCRATCH_GB + (DB_GB if part == "full" else 0)
    compute = h * rate
    storage = disk * disk_gb * h / 730
    egress = egress_gb * eg   # the monthly free allowance is credited once, on the total
    return compute + storage + egress, h


CONFIGS = [
    # id, label, which batches go to the cloud and how, PC role for those / for the rest
    ("A", "PC only, 6 h a day", "none"),
    ("B", "Cloud assembles every job, PC does binning, QC and placement", "assembly"),
    ("C", "Cloud runs every job end to end, PC only receives results", "full"),
    ("D", "Split: PC runs batches 0 to 2 end to end, cloud runs 3 to 12 end to end", "split"),
]
PC_BATCHES_D = {"0", "1", "2"}


def evaluate(batches, m, cfg, spot):
    total_cost = total_cloud_h = total_pc_h = egress_gb = 0.0
    per_batch = []
    for bid, title, jobs in batches:
        if cfg == "A" or (cfg == "D" and bid in PC_BATCHES_D):
            c, h, pch = 0.0, 0.0, pc_hours(jobs, "all")
        elif cfg == "B":
            h0 = cloud_hours(jobs, m[4], "assembly")
            c, h = price(m, h0, sum(j["graph_gb"] for j in jobs), spot)
            egress_gb += sum(j["graph_gb"] for j in jobs)
            pch = pc_hours(jobs, "after")
        else:
            h0 = cloud_hours(jobs, m[4], "full")
            c, h = price(m, h0, sum(j["results_gb"] for j in jobs), spot, part="full")
            egress_gb += sum(j["results_gb"] for j in jobs)
            pch = 0.0
        per_batch.append((bid, title, len(jobs), h, c, pch))
        total_cost += c
        total_cloud_h += h
        total_pc_h += pch
    if cfg != "A":
        setup = SETUP_H["assembly" if cfg == "B" else "full"]
        sc, _ = price(m, setup, 0, False, part="full" if cfg != "B" else "assembly")
        total_cost += sc + m[10] - min(m[9], egress_gb) * m[8]
        total_cloud_h += setup
    return total_cost, total_cloud_h, total_pc_h, per_batch


def days(cloud_h, pc_h, machines=1):
    """Calendar days: the cloud runs day and night, the PC 6 h a day; both at once."""
    return max(cloud_h / 24 / machines, pc_h / PC_HOURS_PER_DAY)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--batches", action="store_true", help="also print every batch per machine")
    ap.add_argument("--csv", type=Path, default=HERE / "cloud_cost.csv")
    a = ap.parse_args(argv)
    batches = load_jobs()
    rows = []
    pc_all = sum(pc_hours(j, "all") for _, _, j in batches)
    print(f"A  PC only: {pc_all:.0f} PC hours, {pc_all / PC_HOURS_PER_DAY:.0f} days at 6 h a day, "
          f"electricity about ${pc_all * PC_KW * KWH_USD:.0f}")
    for cfg, label, _ in CONFIGS[1:]:
        print(f"\n{cfg}  {label}")
        print(f"   {'machine':28} {'spot':>4} {'cloud h':>8} {'PC h':>6} {'cost $':>7} {'days, 1 machine':>16} {'2 machines':>10}")
        for m in MACHINES:
            for spot in ((False, True) if m[6] else (False,)):
                cost, ch, pch, per = evaluate(batches, m, cfg, spot)
                d1, d2 = days(ch, pch), days(ch, pch, 2)
                print(f"   {m[0]:28} {'yes' if spot else 'no':>4} {ch:8.0f} {pch:6.0f} {cost:7.0f} {d1:16.1f} {d2:10.1f}")
                for bid, title, n, h, c, p in per:
                    rows.append({"config": cfg, "machine": m[0], "spot": spot, "batch": bid, "title": title, "jobs": n,
                                 "cloud_hours": round(h, 1), "cloud_usd": round(c, 2), "pc_hours": round(p, 1)})
                rows.append({"config": cfg, "machine": m[0], "spot": spot, "batch": "all", "title": "total incl. setup",
                             "jobs": sum(r[2] for r in per), "cloud_hours": round(ch, 1), "cloud_usd": round(cost, 2),
                             "pc_hours": round(pch, 1)})
                if a.batches:
                    for bid, title, n, h, c, p in per:
                        print(f"      batch {bid:>2} {n:3} jobs  cloud {h:6.1f} h  ${c:7.2f}  PC {p:5.1f} h  {title}")
    with open(a.csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {a.csv}")


if __name__ == "__main__":
    main()
