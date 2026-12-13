"""Forecast wall time, peak RAM and disk use of the algae pilot on the PC.

Reads the pilot shortlist and the co-assembly sets, applies the model fitted to the bm-graph
and solver runs already timed on the PC (pc_assembly_timings.tsv), and writes one row per job
to pilot_estimate.csv plus a summary on screen.

    python research/pilot-estimate/estimate.py
    python research/pilot-estimate/estimate.py --summary D:\\Algae_Data\\pilot\\pilot_summary.tsv

With --summary, finished jobs' measured assembly hours and peak RAM rescale the forecast for
the jobs still to run (median of measured / predicted). Pure standard library.
"""

from __future__ import annotations

import argparse
import csv
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHORTLIST = HERE.parent / "pilot-shortlist" / "algae_pilot_shortlist.csv"

# ---- runner settings (pilot.example.toml / config.py defaults)
CAP_GBP = 10.0
STREAM_FACTOR = 1.15              # runs above cap x this are streamed, not prefetched
FASTQ_GB_PER_GBP = 2.4            # runner's own disk estimate for uncompressed FASTQ
COASSEMBLY = {                    # pilot.example.toml
    "PRJNA1233604_hotspring": ["SRR32674778", "SRR32674777", "SRR32674780"],
    "PRJNA530373_river": ["SRR31615982", "SRR31615984", "SRR31615985", "SRR31615986"],
    "PRJNA1403615_hypersaline": ["SRR37523376", "SRR37523348", "SRR37523393"],
}

# ---- model fitted to the 8 PC runs in pc_assembly_timings.tsv (24 threads)
# assembly seconds = A_G * Gbp + A_D * distinct19mers(100 M) + A_0   (within 15% on the runs of 1.4 Gbp or more)
A_G, A_D, A_0 = 634.0, 470.0, -562.0
# peak memory GB   = M_G * Gbp + M_D * distinct19mers(100 M) + M_0
M_G, M_D, M_0 = 2.27, 2.99, 0.65
# The fit spans 0.8 to 3.2 Gbp; the pilot runs at up to 10. Power-law fits of the same runs put
# a 10 Gbp job at 1.2x to 2.7x the linear value, and --max-ram-gb makes bm-graph spill k-mer
# buffers to disk, which costs time. Central = 1.5x the linear value; range 1x to 2.5x.
ASM_CENTRAL, ASM_LOW, ASM_HIGH = 1.5, 1.0, 2.5
SOLVER_S_PER_MB = 4.4            # solver seconds per Mb of assembly (T2 4.0, T4 4.4)
ASM_MB_PER_M_KMERS = 0.95        # assembly Mb ~ 0.95 x distinct 19-mers (M) in every PC run
GRAPH_BYTES_PER_BP = 4.5         # bm-graph output folder size per assembled bp (T1, T2)
SPILL_BYTES_PER_BASE = 2 / 3 + 1 / 4   # super-k-mer spill (table.rs) + quality spill (io.rs)
MAX_RAM_GB = 46 * 1.073741824    # --max-ram-gb 46 is GiB in bm-graph: 49.4 GB
NEAR_CAP = 0.85                  # flag jobs forecast within 15% of the cap

# Sample complexity: distinct 19-mers (millions) expected at a full 10 Gbp, by class.
# PC anchors at 1.4 Gbp: culture 19 M, pond metagenome 73 M, Chlamydomonas mock 115 M.
# A metagenome's distinct k-mers grow more slowly than its reads: scaled by Gbp^0.7.
CLASS_KMERS_10G = {"low": 150.0, "medium": 400.0, "high": 700.0, "very_high": 1000.0}
CLASS_NOTE = {
    "low": "one alga or a hot-spring community dominates",
    "medium": "plankton, freshwater, saline, polar or snow community",
    "high": "diverse or host-laden: wastewater, soil, crust, lichen, host genome libraries",
    "very_high": "coral or jellyfish host library: a 400-500 Mb animal genome at about 20x plus its symbiont",
}

# Steps after binning, hours: (low, central, high)
QC_H = (0.15, 0.4, 1.0)          # DIAMOND blastx of bins >= 2 Mb against a 10-30 GB protein set, euk_qc
PLACE_H = (0.05, 0.15, 0.3)      # BLAST+, MAFFT, FastTree on a few markers
ARCHIVE_H = 0.05

# Download: overlapped with the previous job (fetch_ahead = 1), so it only adds to the wall
# time where it is longer than the job ahead of it.
SRA_GB_PER_GBP = (0.35, 0.6)      # SRA Lite .. normalized
WIFI_MB_S = 20.0                  # prefetch over Wi-Fi, assumed
STREAM_FASTQ_MB_S = 8.0           # fastq-dump -X streaming output rate, assumed
CONVERT_MIN_PER_10GBP = 15.0      # fasterq-dump on 8 threads, HDD to NVMe


def complexity(row: dict) -> str:
    hab = row["habitat"]
    genome = float(row["assumed_genome_mb"] or 0)
    euk = float(row["stat_euk_pct"] or 0)
    if genome >= 500:          # the coral and jellyfish host libraries (Symbiodiniaceae targets)
        return "very_high"
    if row["library_pool"] == "HOSTGEN" or hab in ("pond_wastewater", "soil_sediment", "biocrust",
                                                    "lichen", "symbiont_host"):
        return "high"
    if hab == "acid_hot" or euk >= 30:
        return "low"
    return "medium"


def ram_flag(ram: float, single_end: bool) -> str:
    if single_end:
        return "skipped: single-end (runner skips until [commands] assemble_single is set)"
    if ram > MAX_RAM_GB:
        return "over the cap: bm-graph must spill or page; likely very slow or fails"
    if ram > NEAR_CAP * MAX_RAM_GB:
        return "near the cap: may spill to disk and run slower"
    return ""


def kmers_m(cls: str, gbp: float) -> float:
    return CLASS_KMERS_10G[cls] * (gbp / CAP_GBP) ** 0.7


def job_estimate(name, rank, slice_, cls, runs, layout, note=""):
    """runs: list of (acc, gbp_total, cap_share)."""
    gbp_asm = sum(min(g, c) for _, g, c in runs)
    fetched_gbp = 0.0
    sra_gb = [0.0, 0.0]
    fetch_h = 0.0
    modes = []
    for _, g, c in runs:
        if g <= c * STREAM_FACTOR:
            modes.append("prefetch")
            fetched_gbp += g
            for i in (0, 1):
                sra_gb[i] += g * SRA_GB_PER_GBP[i]
            fetch_h += g * SRA_GB_PER_GBP[1] * 1000 / WIFI_MB_S / 3600 + CONVERT_MIN_PER_10GBP * g / 10 / 60
        else:
            modes.append("stream")
            fetched_gbp += c
            fetch_h += c * FASTQ_GB_PER_GBP * 1000 / STREAM_FASTQ_MB_S / 3600
    d = kmers_m(cls, gbp_asm)
    lin_s = max(60.0, A_G * gbp_asm + A_D * d / 100 + A_0)
    asm_h = [lin_s * f / 3600 for f in (ASM_LOW, ASM_CENTRAL, ASM_HIGH)]
    ram = M_G * gbp_asm + M_D * d / 100 + M_0
    asm_mb = ASM_MB_PER_M_KMERS * d
    bin_h = SOLVER_S_PER_MB * asm_mb / 3600
    bin_rng = (bin_h * 0.5, bin_h, bin_h * 2)
    tot = [asm_h[i] + bin_rng[i] + QC_H[i] + PLACE_H[i] + ARCHIVE_H for i in range(3)]
    fastq_gb = fetched_gbp * FASTQ_GB_PER_GBP
    spill_gb = gbp_asm * SPILL_BYTES_PER_BASE
    graph_gb = asm_mb * 1e6 * GRAPH_BYTES_PER_BP / 1e9
    results_gb = 2 * 0.8 * asm_mb / 1000      # bins plus cleaned FASTA, about 80% of the assembly binned
    flag = ram_flag(ram, layout != "PAIRED")
    return {
        "rank": rank, "job": name, "slice": slice_, "complexity": cls, "fetch_mode": "+".join(sorted(set(modes))),
        "gbp_assembled": round(gbp_asm, 2), "est_distinct_19mers_M": round(d),
        "assemble_h": round(asm_h[1], 2), "assemble_h_low": round(asm_h[0], 2), "assemble_h_high": round(asm_h[2], 2),
        "bin_h": round(bin_rng[1], 2), "job_h": round(tot[1], 2), "job_h_low": round(tot[0], 2),
        "job_h_high": round(tot[2], 2), "fetch_h": round(fetch_h, 2),
        "peak_ram_gb": round(ram, 1), "fastq_gb": round(fastq_gb, 1), "spill_gb": round(spill_gb, 1),
        "graph_gb": round(graph_gb, 1), "sra_kept_gb_low": round(sra_gb[0], 1), "sra_kept_gb_high": round(sra_gb[1], 1),
        "results_gb": round(results_gb, 2),
        "download_gb": round(sum(g if g <= c * STREAM_FACTOR else c
                                 for _, g, c in runs) * SRA_GB_PER_GBP[1], 1), "flag": flag, "note": note,
        "_skip": layout != "PAIRED",
    }


def build(rows):
    by_acc = {r["acc"]: r for r in rows}
    jobs = []
    for r in sorted(rows, key=lambda r: int(r["rank"])):
        g = float(r["gbp_total"])
        jobs.append(job_estimate(r["acc"], int(r["rank"]), r["slice"], complexity(r),
                                 [(r["acc"], g, CAP_GBP)], r["librarylayout"].upper(), r["dominant_genus"]))
    for i, (name, accs) in enumerate(COASSEMBLY.items()):
        share = CAP_GBP / len(accs)
        runs, classes = [], []
        for a in accs:
            r = by_acc.get(a)
            # not in the shortlist: size unknown, so the runner streams its share
            runs.append((a, float(r["gbp_total"]) if r else 1e9, share))
            if r:
                classes.append(complexity(r))
        order = list(CLASS_KMERS_10G)
        cls = max(classes, key=order.index) if classes else "medium"
        jobs.append(job_estimate(name, 100000 + i, "coassembly", cls, runs, "PAIRED", ",".join(accs)))
    return jobs


def rescale(jobs, summary: Path):
    with open(summary, newline="", encoding="utf-8-sig") as fh:
        done = {r["job"]: r for r in csv.DictReader(fh, delimiter="\t")}
    t_ratio, m_ratio = [], []
    for j in jobs:
        r = done.get(j["job"])
        if not r:
            continue
        try:
            t_ratio.append(float(r["assemble_h"]) / j["assemble_h"])
        except (KeyError, ValueError, ZeroDivisionError):
            pass
        try:
            m_ratio.append(float(r["assemble_peak_ram_gb"]) / j["peak_ram_gb"])
        except (KeyError, ValueError, ZeroDivisionError):
            pass
    ft = statistics.median(t_ratio) if t_ratio else 1.0
    fm = statistics.median(m_ratio) if m_ratio else 1.0
    for j in jobs:
        if j["job"] in done and done[j["job"]].get("status") == "done":
            j["note"] = (j["note"] + "; finished").strip("; ")
        for asm, tot in (("assemble_h", "job_h"), ("assemble_h_low", "job_h_low"),
                         ("assemble_h_high", "job_h_high")):
            new = round(j[asm] * ft, 2)
            j[tot] = round(j[tot] + new - j[asm], 2)
            j[asm] = new
        j["peak_ram_gb"] = round(j["peak_ram_gb"] * fm, 1)
        j["flag"] = ram_flag(j["peak_ram_gb"], j["_skip"])
    print(f"rescaled from {len(t_ratio)} measured assemblies: time x{ft:.2f}, RAM x{fm:.2f}")
    return {j for j in done if done[j].get("status") == "done"}


def nvme_peak(jobs):
    """Largest scratch use while job i assembles and job i+1 downloads ahead."""
    run = [j for j in jobs if not j["_skip"]]
    peak, who = 0.0, ""
    for a, b in zip(run, run[1:] + [None]):
        here = a["fastq_gb"] + a["spill_gb"] + a["graph_gb"]
        if b:
            here += b["fastq_gb"] * (2 if b["fetch_mode"] == "prefetch" else 1)  # fasterq-dump temp
        if here > peak:
            peak, who = here, a["job"] + (" + " + b["job"] if b else "")
    return peak, who


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--shortlist", type=Path, default=SHORTLIST)
    ap.add_argument("--summary", type=Path, help="pilot_summary.tsv from the runner, to rescale")
    ap.add_argument("--out", type=Path, default=HERE / "pilot_estimate.csv")
    a = ap.parse_args(argv)
    with open(a.shortlist, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    jobs = build(rows)
    finished = rescale(jobs, a.summary) if a.summary else set()
    cols = [k for k in jobs[0] if not k.startswith("_")]
    with open(a.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(jobs)

    todo = [j for j in jobs if not j["_skip"] and j["job"] not in finished]
    first_fetch = todo[0]["fetch_h"] if todo else 0
    stall = sum(max(0.0, b["fetch_h"] - a["job_h"]) for a, b in zip(todo, todo[1:]))
    tot = [sum(j[k] for j in todo) + first_fetch + stall for k in ("job_h_low", "job_h", "job_h_high")]
    peak, who = nvme_peak(jobs)
    sra = [sum(j[k] for j in jobs if not j["_skip"]) for k in ("sra_kept_gb_low", "sra_kept_gb_high")]
    res = sum(j["results_gb"] for j in jobs if not j["_skip"])
    print(f"jobs: {len(jobs)} ({len(jobs) - len(todo) - len(finished)} skipped, {len(finished)} finished, {len(todo)} to run)")
    print(f"wall time: {tot[1]:.0f} h central ({tot[1] / 24:.1f} days), range {tot[0]:.0f} to {tot[2]:.0f} h "
          f"({tot[0] / 24:.1f} to {tot[2] / 24:.1f} days); download stalls {stall:.1f} h")
    by = {}
    for j in todo:
        by.setdefault(j["complexity"], []).append(j)
    for c in CLASS_KMERS_10G:
        js = by.get(c, [])
        if js:
            print(f"  {c:9} {len(js):3} jobs  {sum(j['job_h'] for j in js):6.0f} h  "
                  f"peak RAM {min(j['peak_ram_gb'] for j in js):.0f}-{max(j['peak_ram_gb'] for j in js):.0f} GB")
    print(f"NVMe peak: {peak:.0f} GB ({who}); plus 20 GB the runner keeps free")
    inline = sum(j["fetch_h"] for j in todo[1:])
    print(f"without download-ahead (scratch short of room) add about {inline:.0f} h")
    print(f"internet download: up to {sum(j['download_gb'] for j in todo):.0f} GB")
    print(f"D: .sra cache {sra[0]:.0f}-{sra[1]:.0f} GB (keep_sra = true), results {res:.0f} GB")
    for j in jobs:
        if j["flag"]:
            print(f"  ! {j['rank']:>6} {j['job']:26} {j['peak_ram_gb']:5.1f} GB  {j['flag']}")
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
