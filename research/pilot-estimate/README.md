# How long the pilot will take on the PC, and whether it fits

Forecast for running the whole pilot shortlist (111 runs, plus the three co-assembly sets: 114 jobs) through `pilot_runner` on the Threadripper 2970WX (24 cores, 64 GB, 512 GB NVMe for scratch, 4 TB WD Red as D:). Written 2026-12-13, before any real pilot job has run.

## Bottom line

| | Forecast |
|---|---|
| Jobs that run | 113 (one control, ERR10493237, is single-end and is skipped as configured) |
| Wall time, running day and night | **about 19 days** (range 11 to 34 days) |
| A typical job | 3.5 h for a culture-like sample, 4.3 h for plankton, 5.2 h for a diverse or host-heavy sample, all at the 10 Gbp cap |
| The 3 positive controls | about 10.5 h together: one overnight run |
| Peak RAM per job | 28 GB (culture-like) to 35 GB (plankton) to 44 GB (diverse) at 10 Gbp. bm-graph is capped at 46 GiB (49.4 GB) |
| Jobs at risk on RAM | 3 forecast over the cap, 19 within 15% of it (lists below) |
| NVMe scratch | peaks at about 90 GB, plus the 20 GB the runner keeps free: **keep 150 GB free on C:** |
| D: | 115 to 200 GB of cached `.sra` files plus about 70 GB of results: under 300 GB of the 4 TB |
| Internet | up to about 600 GB downloaded in total |
| 128 GB RAM | Not needed to start. It would matter for the 22 flagged jobs and for raising the cap above 10 Gbp; decide after the first ten jobs (section 6) |

The time figures are an extrapolation from runs of at most 3.2 Gbp to jobs of 10 Gbp, so treat them as the right order of magnitude, not a schedule. The first jobs replace them with measured numbers (section 7).

## 1. What the forecast is built on

Nine `bm-graph` assemblies and their solver runs were already timed on this PC at 24 threads during the solver work (`work\tiers\T*\asm.log` and `mag-research\results\solver_changes_log.tsv`). They are copied into [pc_assembly_timings.tsv](pc_assembly_timings.tsv):

| Test | Input | Assembly | Peak memory |
|---|---|---|---|
| T1, *O. tauri* culture | 1.26 Gbp | 3.5 min | 5.5 GB |
| T2, Hawaii pond metagenome | 1.42 Gbp | 10.5 min | 5.4 GB |
| T6, 18-species gut mock | 2.55 Gbp | 26 min | 7.6 GB |
| T7, algal culture | 2.86 Gbp | 22.5 min | 8.3 GB |
| T4, *Chlamydomonas* plus 3 bacteria | 3.22 Gbp | 33.6 min | 11.7 GB |

Assembly time and memory both follow two things: the bases read, and the number of distinct k-mers, which is set by how much different DNA the sample holds. A fit on the 8 runs with both numbers recorded matches the five runs of 1.4 Gbp or more to within 15% on time and memory; it is off by up to a factor of 2 on time for the three smallest runs, which matter least here:

- assembly seconds = 634 × Gbp + 470 × (distinct 19-mers in 100 M) − 562
- peak GB = 2.27 × Gbp + 2.99 × (distinct 19-mers in 100 M) + 0.65

The solver took about 4.4 s per Mb of assembly (T2 4.0, T4 4.4) and never more than 2 GB.

**From 3 to 10 Gbp.** No PC run has been bigger than 3.2 Gbp, and every pilot job but a few is 10 Gbp. Power-law fits through the same runs put a 10 Gbp assembly at 1.2 to 2.7 times the straight-line figure. (bm-graph also moves its k-mer buffers to disk when they do not fit beside the table under `--max-ram-gb`, but at 10 Gbp that should happen mainly for the flagged jobs in section 3.) The central forecast is therefore 1.5 times the straight line, with a range of 1 to 2.5 times.

**How complex each sample is.** Distinct k-mers are not known before a run, so each run gets a class from its shortlist row, with an assumed k-mer count at 10 Gbp:

| Class | Which runs | Distinct 19-mers at 10 Gbp | Jobs |
|---|---|---|---|
| low | One alga or a hot-spring community dominates (STAT eukaryote share 30% or more, or acid hot springs) | 150 M | 17 |
| medium | Plankton, freshwater, saline, polar, snow | 400 M | 64 |
| high | Wastewater ponds, soil, crusts, lichens, symbiont hosts, host-genome libraries | 700 M | 29 |
| very high | Coral and jellyfish host libraries (a 400 to 500 Mb animal genome at about 20x) | 1,000 M | 3 |

For scale, the pond metagenome T2 had 73 M distinct 19-mers at 1.4 Gbp. Smaller runs are scaled down by Gbp^0.7. Co-assemblies take the class of their most complex member.

**The other steps.** QC (DIAMOND `blastx` of bins of 2 Mb or more against the 10 to 30 GB reduced protein set, then euk_qc): 0.4 h, range 0.15 to 1 h. Placement: 0.15 h. Archive: a few minutes. These have not been timed on real bins yet.

**Downloads** run one job ahead, during the whole of the job before, so they add to the wall time only when longer than that job. At an assumed 20 MB/s over Wi-Fi for `prefetch` and 8 MB/s for streamed `fastq-dump -X`, a download takes 0.1 to 0.8 h against jobs of 3 to 5 h, so they stay hidden. If the scratch disk is too full to download ahead, the runner downloads each job in turn instead, which adds about 67 h.

## 2. Time

| | Jobs | Hours, central |
|---|---|---|
| low | 17 | 56 |
| medium | 64 | 249 |
| high | 29 | 126 |
| very high | 3 | 18 |
| **All** | **113** | **450 h, about 19 days** (range 275 to 807 h, 11 to 34 days) |

Assembly is about 70% of each job and the solver about 10 to 15%. Restarts, Windows updates and failed jobs come on top. Per-job figures are in [pilot_estimate.csv](pilot_estimate.csv).

## 3. RAM: runs that may not fit

The runner assembles one job at a time with `--max-ram-gb 46`. Windows itself was using about 16 GB (plan, section 6), which leaves about 52 GB for the job, so the cap is the real limit. Before each assembly the runner waits up to 20 minutes for 48 GB to be free and then starts anyway, so close other programs during the batch.

**Forecast over the cap (3 jobs).** These are the host libraries targeted for organelles only; their nuclear coverage was already estimated at zero.

| Rank | Run | Host | Forecast |
|---|---|---|---|
| 104 | SRR10386858 | *Cassiopea* (jellyfish) | 53 GB |
| 105 | SRR10386857 | *Cassiopea* (jellyfish) | 53 GB |
| 107 | SRR10571397 | *Acropora* (coral) | 53 GB |

bm-graph caps the parts it can spill, but not its k-mer table, so these are likely to run very slowly or fail. They are near the end of the rank order already; leave them last. Organelles are high-copy, so about 3 Gbp would be enough for what these runs are for. The runner has one global cap, so that would mean a separate batch with `cap_gbp = 3` (check first how the runner treats jobs already in its state when the cap changes).

**Forecast within 15% of the cap (19 jobs).** All are diverse or host-heavy samples at the full 10 Gbp. They should fit but may spill to disk and run slower than forecast: ranks 36, 65, 68, 77, 78, 81, 87 to 92 (the wastewater ponds of slice F), 96 to 99 and 101 to 103 (slice D hosts).

**Everything else** (91 jobs) is forecast at about 35 GB or less.

**The single-end control.** ERR10493237 (*Chlorella variabilis*, rank 111) is one of the four positive controls in slice E. It is single-end, and the runner skips single-end runs until `[commands] assemble_single` is set, so batch 4a will run three controls, not four.

## 4. Disk

**NVMe (C:\AlgaePilot\scratch).** The highest point is while one job assembles and the next downloads: the first job's FASTQ (up to 28 GB; 2.4 GB per Gbp, and a prefetched run is converted whole, up to 11.5 Gbp), its spill files (up to about 9 GB at 10 Gbp; bm-graph writes them to %TEMP%, which is also on C:), its graph (1 to 4 GB), plus the next job's FASTQ and the `fasterq-dump` temporary copy. Worst case about 90 GB, at ranks 56 and 57. The runner only downloads ahead when 80 GB more than the download is free (60 GB for the assembly plus 20 GB reserve). With **150 GB free on C:**, as the plan says, downloads always overlap; with less, the batch takes about 67 h longer but still works.

**D: (WD Red).**

| What | Size |
|---|---|
| `.sra` cache, kept for the 45 runs small enough to prefetch (`keep_sra = true`) | 115 to 200 GB (SRA Lite to normalized format) |
| Results: bins, cleaned FASTA, QC and placement | about 70 GB |
| Logs, state, report | under 1 GB |
| Graphs | none (`keep_graph = false`; about 1 to 4 GB a job if turned on) |

So under 300 GB on top of the databases already there. `keep_sra = false` would save the cache, but there is no need.

**Internet.** Up to about 600 GB in total: the whole of the 45 prefetched runs and about 10 Gbp of each streamed one.

## 5. Order and concurrency

- **One assembly at a time, 24 threads**, as configured. Two at once would need about 70 GB for two medium jobs. Whether 48 threads (SMT) beats 24 has not been measured: phase 0 called for timing one sample at 16, 24 and 48 threads, and every PC run so far used 24. Timing the second control at 48 would answer it.
- **Batch 1, the 3 runnable controls** (`--slice E`): about 10.5 h. Check their recovery before going on.
- **Batch 2, a memory probe**: one high-class job early, ideally a soil or crust sample such as rank 36 (`--only SRR35626486`) or rank 68 (`--only SRR10948661`), about 5 h each. (The wastewater runs of slice F are classed high for their habitat, but most of their reads are one eukaryote, so they may well come in lower.) If its measured peak is above about 42 GB, lower `cap_gbp` to 8 for the rest of the high class before reaching them, as the plan's risk 2 allows.
- **Then the rest in rank order** (`run` with no filter). The runner already puts co-assemblies last, and the three over-cap host libraries sit at ranks 104 to 107, near the end.

## 6. Would 128 GB of RAM matter?

Not for the pilot as configured. Jobs run one at a time and assembly is limited by the CPU, so more RAM does not make a typical job faster. It would help in three cases:

1. **The 22 flagged jobs.** With `--max-ram-gb` raised to about 100, they would not spill, and the three host libraries would probably fit. That is about a fifth of the shortlist.
2. **A cap above 10 Gbp.** Many algae in the shortlist are a small share of their sample, and Xu's own 9.5 to 18 Gbp tier used 92 to 95 GB. 128 GB is what would allow 15 to 20 Gbp jobs for low-coverage targets.
3. **Overlapping jobs.** Running QC and placement of one job while the next assembles would save perhaps 10 to 15% of the wall time, but the runner would need changing to do it.

Decide after the controls and the memory probe: if measured peaks are well under the forecast, 64 GB is enough for this pilot.

## 7. Updating the forecast once jobs have run

```
python research/pilot-estimate/estimate.py --summary D:\Algae_Data\pilot\pilot_summary.tsv
```

This reads the measured assembly hours and peak RAM of finished jobs from the runner's `pilot_summary.tsv`, rescales the forecast for the remaining jobs by the median of measured over forecast, and prints the new totals and flags. Without `--summary` it regenerates `pilot_estimate.csv` as published here. Standard library only.

## Assumptions to check

- The size of the step from 3 to 10 Gbp (section 1) is the largest uncertainty. The first three controls settle it.
- The complexity classes are a judgement from the shortlist's STAT numbers and habitat, not a measurement.
- QC time depends on the size of the DIAMOND database actually built, which is not yet on the PC.
- Download speeds are assumed. They matter only if they fall below about 3 MB/s.
- Free space on C: and D: was not checked for this report.
