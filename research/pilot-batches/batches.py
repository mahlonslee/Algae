"""Split the pilot into download batches and print the runner command for each.

Reads the per-job forecast (research/pilot-estimate/pilot_estimate.csv, or the measured
rescale that pc_runbook step 20 writes) and the batch list below, and writes pilot_batches.csv
(one row per job with its batch) plus a per-batch summary: jobs, hours, download, disk.

    python research/pilot-batches/batches.py                       # summary of every batch
    python research/pilot-batches/batches.py --batch 3             # one batch: jobs and its command
    python research/pilot-batches/batches.py --estimate C:\\...\\pilot_estimate_measured.csv

Pure standard library. Batch membership is by shortlist rank, so a shortlist refresh that
renumbers runs needs this list checked; the script stops if a rank is missing or doubled.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ESTIMATE = HERE.parent / "pilot-estimate" / "pilot_estimate.csv"
sys.path.insert(0, str(HERE.parent / "pilot-estimate"))
sys.dont_write_bytecode = True
import estimate as est  # noqa: E402  (job_estimate, for the reduced-cap batch)

CO_HOT, CO_RIVER, CO_SALT = "co_PRJNA1233604_hotspring", "co_PRJNA530373_river", "co_PRJNA1403615_hypersaline"

# (id, title, ranks, extra jobs, gate). Ranks run in rank order; co-assemblies last in their batch.
BATCHES = [
    ("0", "Positive controls", [108, 109, 110, 111], [],
     "Already planned (pc_runbook step 18). Rank 111 is single-end and is skipped."),
    ("1", "Memory probe: one soil and one biocrust sample", [36, 68], [],
     "Run right after the controls pass. If either peaks above about 42 GB, set cap_gbp = 8 "
     "for batches 8 to 11 (the high-complexity ones), and back to 10 after."),
    ("2", "Acid hot springs (red algae, Coccomyxa)", [1, 2, 3, 5, 17, 18, 69, 70], [CO_HOT],
     "Simplest samples, highest expected yield: a good first real batch."),
    ("3", "Marine plankton I: Ostreococcus and Micromonas", [8, 9, 10, 11, 12, 13, 14, 15, 16,
                                                             30, 31, 32, 34, 35, 37, 38], [], ""),
    ("4", "Marine plankton II: Bathycoccus, diatoms, Aureococcus", [20, 22, 23, 24, 26, 27, 28, 29,
                                                                    25, 33, 47, 48, 51, 55, 60, 93], [], ""),
    ("5", "Freshwater lakes and rivers", [6, 7, 19, 21, 40, 41, 44, 45, 52, 54, 56], [CO_RIVER], ""),
    ("6", "Hypersaline ponds and lakes", [4, 42, 43, 46, 57, 71, 72, 73, 74, 75], [CO_SALT],
     "Rank 57 is labelled freshwater but is a member of the hypersaline co-assembly, so it runs here."),
    ("7", "Snow, ice, polar sea and a bloom", [61, 62, 63, 64, 76, 82, 84, 86], [], ""),
    ("8", "Lichens, biocrusts and soil", [53, 58, 59, 65, 66, 67, 99, 106], [],
     "High complexity; ranks 65 and 99 are near the RAM cap. Follow the memory probe's verdict on cap_gbp."),
    ("9", "Wastewater and culture ponds", [77, 78, 79, 80, 81, 87, 88, 89, 90, 91, 92], [],
     "Nine of eleven are near the RAM cap. Close other programs for this batch."),
    ("10", "Symbiont hosts (fit in RAM)", [39, 94, 95, 96, 97, 98, 100, 102], [],
     "Host-genome libraries; the host screen in [host] must list their hosts (prepare_hosts.py does this)."),
    ("11", "Emiliania: after the 150 or 200 Mb decision", [49, 50, 83, 85, 101, 103], [],
     "Hold until package 4 has chosen 150 or 200 Mb: E. huxleyi is about 168 Mb, so at 150 Mb its "
     "genome would be cut into pieces. Ranks 101 and 103 are near the RAM cap."),
    ("12", "Coral and jellyfish host libraries, at a 3 Gbp cap", [104, 105, 107], [],
     "Over the RAM cap at 10 Gbp. Organelles only (Symbiodinium's 1.1 Gb nucleus is out of reach), "
     "so run them last with cap_gbp = 3 in pilot.toml, then set it back to 10."),
]
REDUCED_CAP = {"12": 3.0}

PS_SETUP = "\n".join([
    r'cd "C:\LLM Projects\Algae_ID\Algae\pilot_runner"',
    r'$env:PYTHONPATH = "$PWD\src"',
    r'$mafft = (Get-ChildItem C:\bio\mafft -Recurse -Filter mafft.bat | Select-Object -First 1).DirectoryName',
    r'$env:PATH = "C:\bio\bin;$mafft;$env:PATH"',
    r'$PY = "C:\LLM Projects\Algae_ID\.venv\Scripts\python.exe"',
])


def command(bid: str, jobs: list[str], verb: str = "run") -> str:
    sel = "--slice E" if bid == "0" else "--only " + " ".join(jobs)
    return f"& $PY -m pilot_runner {verb} --config pilot.toml {sel}"


def reduced(row: dict, shortlist: dict, cap: float) -> dict:
    r = shortlist[row["job"]]
    return est.job_estimate(row["job"], int(row["rank"]), row["slice"], row["complexity"],
                            [(row["job"], float(r["gbp_total"]), cap)], r["librarylayout"].upper(), row["note"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--estimate", type=Path, default=ESTIMATE)
    ap.add_argument("--shortlist", type=Path, default=est.SHORTLIST)
    ap.add_argument("--batch", help="print one batch in full")
    ap.add_argument("--out", type=Path, default=HERE / "pilot_batches.csv")
    a = ap.parse_args(argv)

    with open(a.estimate, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    with open(a.shortlist, newline="", encoding="utf-8-sig") as fh:
        shortlist = {r["acc"]: r for r in csv.DictReader(fh)}
    by_rank = {int(r["rank"]): r for r in rows}
    by_job = {r["job"]: r for r in rows}

    seen: dict[str, str] = {}
    out, summary = [], []
    for bid, title, ranks, extra, gate in BATCHES:
        jobs = []
        for rank in sorted(ranks):
            if rank not in by_rank:
                sys.exit(f"batch {bid}: rank {rank} is not in {a.estimate}")
            jobs.append(by_rank[rank])
        jobs += [by_job[j] for j in extra]
        for j in jobs:
            if j["job"] in seen:
                sys.exit(f"{j['job']} is in batch {seen[j['job']]} and batch {bid}")
            seen[j["job"]] = bid
        cap = REDUCED_CAP.get(bid)
        if cap:
            jobs = [{**j, **{k: v for k, v in reduced(j, shortlist, cap).items() if not k.startswith("_")}}
                    for j in jobs]
        run = [j for j in jobs if "single-end" not in j["flag"]]
        f = lambda k: sum(float(j[k]) for j in run)  # noqa: E731
        first_fetch = float(run[0]["fetch_h"]) if run else 0.0
        s = {
            "batch": bid, "title": title, "jobs": len(run), "skipped": len(jobs) - len(run),
            "hours": f("job_h") + first_fetch, "hours_low": f("job_h_low") + first_fetch,
            "hours_high": f("job_h_high") + first_fetch,
            "download_gb": f("download_gb"), "d_drive_gb": f("sra_kept_gb_high") + f("results_gb"),
            "max_ram_gb": max(float(j["peak_ram_gb"]) for j in run),
            "near_cap": sum(1 for j in run if "near the cap" in j["flag"] or "over the cap" in j["flag"]),
            "prefetch": sum(1 for j in run if "prefetch" in j["fetch_mode"]),
            "gate": gate, "cap": cap or 10.0, "names": [j["job"] for j in run],
        }
        summary.append(s)
        for j in jobs:
            out.append({"batch": bid, "batch_title": title, "rank": j["rank"], "job": j["job"],
                        "slice": j["slice"], "habitat": shortlist.get(j["job"], {}).get("habitat", "co-assembly"),
                        "genus": j["note"], "complexity": j["complexity"], "fetch_mode": j["fetch_mode"],
                        "cap_gbp": cap or 10.0, "gbp_assembled": j["gbp_assembled"], "job_h": j["job_h"],
                        "peak_ram_gb": j["peak_ram_gb"], "download_gb": j["download_gb"], "flag": j["flag"]})

    missing = [r["job"] for r in rows if r["job"] not in seen]
    if missing:
        sys.exit(f"jobs in no batch: {', '.join(missing)}")

    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    if a.batch is not None:
        s = next((s for s in summary if s["batch"] == a.batch), None)
        if s is None:
            sys.exit(f"no batch {a.batch}")
        print(f"Batch {s['batch']}: {s['title']}")
        print(f"{s['jobs']} jobs, about {s['hours']:.0f} h ({s['hours_low']:.0f} to {s['hours_high']:.0f}), "
              f"download {s['download_gb']:.0f} GB, D: +{s['d_drive_gb']:.0f} GB, peak RAM {s['max_ram_gb']:.0f} GB")
        if s["gate"]:
            print(s["gate"])
        print("\nPowerShell, once per window:\n" + PS_SETUP)
        print("\nPreview, then run:")
        print(command(s["batch"], s["names"], "plan"))
        print(command(s["batch"], s["names"]))
        return 0

    print(f"{'batch':>5}  {'jobs':>4}  {'hours':>14}  {'days':>4}  {'download':>8}  {'D: +':>5}  "
          f"{'RAM':>4}  {'near cap':>8}  title")
    for s in summary:
        print(f"{s['batch']:>5}  {s['jobs']:>4}  {s['hours']:5.0f} ({s['hours_low']:3.0f}-{s['hours_high']:3.0f})  "
              f"{s['hours'] / 24:4.1f}  {s['download_gb']:6.0f} GB  {s['d_drive_gb']:3.0f} GB  {s['max_ram_gb']:4.0f}  "
              f"{s['near_cap']:>8}  {s['title']}")
    t = lambda k: sum(s[k] for s in summary)  # noqa: E731
    print(f"{'all':>5}  {t('jobs'):>4}  {t('hours'):5.0f} ({t('hours_low'):3.0f}-{t('hours_high'):3.0f})  "
          f"{t('hours') / 24:4.1f}  {t('download_gb'):6.0f} GB  {t('d_drive_gb'):3.0f} GB")
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
