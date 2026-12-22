# pilot_runner: one command for the algae pilot, with resume

Runs the pilot shortlist (`research/pilot-shortlist/algae_pilot_shortlist.csv`, 111 runs after the refresh; jobs are named by accession, plus the three co-assembly sets) through the per-sample workflow of `research/algae-adaptation-plan.md` section 4.2, one job at a time, on native Windows:

| Step | What runs | Output |
|---|---|---|
| `fetch` | Runs up to 1.15 × the cap: `prefetch` to the `.sra` cache on D:, then `fasterq-dump` to the NVMe. Bigger runs: `fastq-dump -X N` streams only the first N spots, where N is worked out from a 2,000-spot probe so that the job gets 10 Gbp | FASTQ on the NVMe |
| `assemble` | `bm-graph` (Xu's assembler, ported) with `--max-bases` at the cap and `--max-ram-gb 46` | Assembly graph |
| `bin` | The solver, `opus_onephase.run --algae --no-uemb` | `kept_bins/` |
| `qc` | Bins of 2 Mb or more: the host-genome screen (`host_filter`, when `[host]` is set), DIAMOND blastx (plus Tiara, the marker scanner and an rRNA finder when configured), then `euk_qc` (PR 1). Then the organelle track (`euk_qc organelles`): the closed circles and the bins too small for the check (5 kb up to `min_bin_mb`) are typed as plastid or mitochondrion and paired with a nuclear bin, on the same DIAMOND and Tiara run | Tiers HQ / MQ / LQ / rejected, cleaned FASTA with host DNA removed, organelle splits; `qc\organelles\` with organelle types, pairings and paired FASTA |
| `place` | Bins that passed QC, the solver's closed circles (`ns1circ*`) and the small bins the organelle track typed as organelles: `algae_markers run` (PR 3), 18S, plastid 16S and rbcL naming, novelty call and tree. Then, when `[ani] db` is set, the genome-level check: each checked bin's cleaned nuclear contigs against the catalog of published algal genomes (`genome_ani`, Xu's 95% ANI over 25% of the bin) | `bins.tsv`, `placements.tsv`, trees; `ani.tsv` |
| `archive` | Bins, QC and placement results copied to D:, scratch deleted | `D:\…\results\<job>\` |

It does no biology itself. It orders the steps, keeps the disks from filling, and makes sure nothing is lost or done twice when the PC restarts. Pure Python standard library, 3.11 or newer.

## Resume: what happens when things go wrong

| Event | What the runner does |
|---|---|
| Crash, power cut, Windows Update restart | Start the same command again. Finished steps are skipped. The step that was cut off is redone from an empty folder. Each step writes to `<step>.partial` and is renamed only when it succeeds, and the state files are written atomically, so a half-written result is never taken as finished |
| Ctrl+C | The running tool and everything it started are ended at once (Windows Job Object), and that step is redone next time |
| `STOP` file | Create an empty file named `STOP` in the data folder: the runner finishes the step it is on and exits cleanly |
| Wi-Fi drops | Download failures while the internet is unreachable are not counted as failures. The runner waits (up to 12 hours by default) and carries on. `prefetch` resumes partial downloads |
| A tool fails or hangs | The job is marked failed with the last lines of the tool's log, its reads and unfinished output are deleted from the NVMe, and the next job starts. Finished steps (graph, bins) are kept, so `run --retry-failed` picks up at the failed step. If the NVMe later runs short, failed jobs' leftovers are removed oldest first (a retry of those starts again from the reads; `keep_failed_work = true` turns this off). Each step has a time limit (assembly 36 h) |
| The same step fails again and again | When 3 jobs in a row fail at the same step, the runner stops the batch (exit code 4): that is a setup problem, such as a wrong database path, not bad samples. Fix it and run with `--retry-failed`. Set `stop_after_same_failures` to change the 3 |
| Scratch deleted | If a step's input folder is missing (for example the graph was deleted), the step that makes it is run again first. Downloaded `.sra` files on D: are reused |
| Disk filling | A download ahead only starts if the NVMe will keep room for the FASTQ, the current assembly (60 GB by default) and a 20 GB reserve; otherwise it waits its turn. A step short of space waits up to 6 hours for room before failing. FASTQ is deleted as soon as the graph exists |
| Two copies started | The second one sees the lock and exits. The lock is released by Windows when the process ends, so it never goes stale |
| Sleep | The runner asks Windows not to sleep while it works. This does not block update restarts. Pause updates during a batch, or use `autostart` below |

The next job's reads are downloaded while the current job assembles (`fetch_ahead = 1`). Assembly, binning, QC and placement run strictly one job at a time.

## Setup on the PC

1. Copy `pilot.example.toml` to `pilot.toml` and fix the lines marked `ADJUST`: paths to sra-tools, `bm-graph.exe`, the solver's library and marker files, the DIAMOND database, taxonomy and organelle list (all three built by `euk_qc\scripts\build_qc_db.ps1`, see `euk_qc/README.md`), and the marker references built with `python -m algae_markers build-ref`.
2. Check the solver command in `[commands] bin` against the `windows-port` branch (`--algae` and `--no-uemb` are the flags from the solver plan).
3. Fill in `[commands] markers` with the BUSCO odb12 lineage folders on the PC (the green-algae and stramenopile sets used in the solver work). It runs `python -m euk_qc scan-markers` (see `euk_qc/README.md`) with the `bm-scg-m4` scanner named in `[env] BM_BM_SCG_M4`, and writes one completeness table per bin. Without it euk_qc cannot measure completeness and every bin is graded `unscored`, so the positive controls fail their tier and completeness checks. Install pyhmmer in the runner's Python (`pip install pyhmmer`) so the scanner's hits are confirmed with real HMMER.
4. Optional but recommended for host-associated samples: run `python "C:\LLM Projects\Algae_ID\host_filter\hosts\prepare_hosts.py" run --db "D:\Algae_Data\db\host" --config "C:\LLM Projects\Algae_ID\pilot_runner\pilot.toml" --threads 24` once. It downloads and sketches human plus the host genome of each coral, sponge, jellyfish, Paramecium and lichen run, and fills `[host]` (see `host_filter/hosts/README.md`). Every job is screened against `default` (for example human), plus the hosts listed for its habitat or for the job itself. A co-assembly also takes the hosts listed under `[host.by_job]` for each of its runs' accessions.
5. Optional but recommended: build the published-genome catalog once for the genome-level novelty check (see `genome_ani/README.md`): `python -m genome_ani catalog --db D:\Algae_Data\db\genome_ani`, then `python -m genome_ani fetch --db D:\Algae_Data\db\genome_ani --threads 16`. It downloads and sketches one genome per algal species from NCBI; it can be stopped and restarted. Set `[ani] db` and `[paths] genome_ani_src`. It can also be done after the pilot has started: `python -m pilot_runner ani` then checks the finished jobs.
6. Add Microsoft Defender exclusions for the scratch, data and database folders (plan section 6.4).
7. Run the checks:

```
cd "C:\LLM Projects\Algae_ID\pilot_runner"
set PYTHONPATH=src
python -m pilot_runner check --config pilot.toml
python -m pilot_runner plan --config pilot.toml --slice E
```

`check` lists each tool, whether the Python packages import, the marker scanner and its lineage sets, the host sketches in use, free space and network. `plan` lists the jobs with their download mode and prints the exact commands for the first one.

## Running

```
python -m pilot_runner run --config pilot.toml --slice E              # batch 4a: the four positive controls
python -m pilot_runner controls --config pilot.toml                     # pass or fail for those controls
python -m pilot_runner run --config pilot.toml --only SRR37784535 SRR29605924
python -m pilot_runner run --config pilot.toml --limit 20               # the first 20 in rank order
python -m pilot_runner run --config pilot.toml                          # everything, co-assemblies last
python -m pilot_runner status --config pilot.toml                       # where each job stands
python -m pilot_runner reset --config pilot.toml SRR29605924 --from bin # redo a job from a step (runner stopped)
python -m pilot_runner reset --config pilot.toml SRR29605924 --skip     # leave a job out
python -m pilot_runner run --config pilot.toml --retry-failed
python -m pilot_runner ani --config pilot.toml                          # genome ANI for finished jobs that lack it (--redo: all again)
python -m pilot_runner sightings --config pilot.toml                    # sightings log for jobs archived before it existed (--redo: all again)
```

**Assembling on another machine.** `python -m pilot_runner run --config cloud.toml --until assemble` downloads and assembles each selected job, exports its graph to `<data>\graphs\<job>\` (or `--export DIR`) with a `graph.json` manifest (runs, read cap, timings, peak memory, SHA-256 of every file) and frees the scratch; nothing after assembly runs. On the PC, `python -m pilot_runner import-graphs --config pilot.toml --from DIR` checks each graph against its manifest, refuses one that is incomplete, damaged, made from other runs or under another read cap (`--force` overrides the last, and replaces a graph already made here), copies it to the job's results folder and marks download and assembly done; `run` then starts those jobs at binning. Run it with the runner stopped. [`cloud/`](../cloud/README.md) has the scripts for a rented Linux machine.

To start again automatically after a restart, `python -m pilot_runner autostart --config pilot.toml` prints a one-line `schtasks` command that starts the runner when you log on. It only prints it; nothing is changed until you run that line.

## Worker mode: several runners on one data folder

`python -m pilot_runner run --worker --config pilot.toml --only JOB` runs exactly one job and is meant to be started by a supervisor, which keeps the queue and decides how many workers run at once. Without `--worker` the runner behaves as described above. A worker differs from the plain runner in these ways only:

| A worker | The plain runner |
|---|---|
| Locks `<data>\locks\JOB.lock`, for as long as it lives | Locks `<data>\runner.lock` |
| Exits with code 3 if another worker is on the job, or if a plain runner (or `reset`, `ani`, `import-graphs`) holds `runner.lock` | Exits with code 3 if another plain runner holds the lock, or if any worker is running. `reset`, `ani` and `import-graphs` refuse in the same cases |
| Obeys the `STOP` file and leaves it in place, so one `STOP` stops every worker; whoever started them clears it | Deletes a `STOP` left from the last session when it starts |
| Tidies unfinished output (`*.partial`, `<job>.old`) of its own job only | Tidies it for every job |
| Writes `logs\JOB\runner.log` | Writes `logs\runner.log` |
| Does not write `pilot_summary.tsv` or the report (run `status` and `report` for those) | Refreshes both after every job |
| When scratch is short, removes a failed job's leftovers only while holding that job's lock | Removes the oldest failed job's leftovers |

The outcome of a worker is read from the job's state file, as always: its exit code is 0 whether the job finished or failed, 3 when a lock was held, 130 when it was stopped. `--retry-failed` works as usual.

`--until fetch` (workers only) downloads the job's reads and stops, leaving them on scratch for the worker that assembles the job later. It does nothing if the reads are already down or no longer needed, and downloads them again if they have gone missing. This is how a supervisor downloads ahead: the plain runner's own download-ahead needs the next job in the same process.

## The supervisor: one queue, several jobs at once

```
python -m pilot_runner.supervisor run    --config pilot.toml              # two lanes, one download ahead
python -m pilot_runner.supervisor run    --config pilot.toml --lanes 1    # one job at a time
python -m pilot_runner.supervisor status --config pilot.toml              # what runs, what is next, what is held
python -m pilot_runner.supervisor stop   --config pilot.toml              # STOP file: workers finish their step
python -m pilot_runner.supervisor stop   --config pilot.toml --now        # also end the workers at once
python -m pilot_runner.supervisor run    --config pilot.toml --retry-failed
python -m pilot_runner.supervisor adopt  --config pilot.toml --from D:\...\lane2 --from-work S:\...\lane2
```

It starts one worker per job and decides only which job goes next and how many run at once. `run` takes the same `--only`, `--slice`, `--limit` and `--no-coassembly` as the runner. Use it or the plain `run`, not both: each refuses while the other works on the data folder.

| | |
|---|---|
| Lanes (`--lanes`, default 2) | Each takes one job from assembly to the archive, in shortlist order, a job whose reads are already down first. A co-assembly runs with no other lane busy. `[run] threads` is per lane, so set it to 12 for two lanes |
| Downloads ahead (`--fetch-slots`, default 1; `--fetch-ahead`, default `[run] fetch_ahead`) | While the lanes are busy, a `--until fetch` worker downloads the next job's reads, as long as fewer than `fetch_ahead` jobs have reads waiting and scratch has room for the reads, every lane's assembly and the reserve |
| Memory | The supervisor does not measure memory. More than one lane is refused unless `[commands] assemble` goes through the resman wrapper (or `--unmanaged` is given) |
| What it remembers | Nothing about what is done: that is each job's state file. What is running is whatever holds a job lock. Its own `<data>\supervisor\supervisor.json` holds each worker's role, jobs held back, and the run of failures |
| Supervisor killed or crashed | The workers carry on (they run in their own process group). Start it again: it finds them by their locks and fills only the free slots |
| Restart or power cut | Everything stops. Start it again: each job resumes at the step that was cut off, with no strike against it |
| A worker dies while the supervisor watches | The job is started once more. If its worker dies again the job is held back (see `status` and `logs\<job>\worker.out`) until `--retry-failed` |
| A job fails a step | Recorded by the runner as always; the lane takes the next job. `--retry-failed` gives failed and held jobs another go |
| 3 jobs in a row fail at one step (`stop_after_same_failures`) | Nothing new is started, exit code 4, and it stays stopped until `--retry-failed` |
| `STOP` file | Nothing new starts, each worker finishes its current step, then the supervisor exits. The next `run` clears it |
| Ctrl+C | The supervisor exits and the workers carry on. `stop --now` ends them |
| Summary and report | Refreshed by the supervisor after each job, and at the end |
| Logs | `logs\supervisor.log`, `logs\<job>\runner.log` and `worker.out`, and each tool's log as before. `<data>\supervisor\status.json` has the current picture for other programs |

`adopt` is for switching from two plain runners on separate data folders to the supervisor: with everything stopped, it moves each job's state file, results, logs and (with `--from-work`) scratch folder from the other data folder into this one. It never moves a job over one that already has work here.

## The sightings log: what a job saw but could not finish

Organisms outside the pipeline's scope (giant genomes such as dinoflagellates, *Euglena* or kelps at low depth, non-algal eukaryotes, algae too incomplete to keep) are written down from outputs the job already has, with no extra tool runs, so the find can be handed to later work or to other groups. When a job is archived, `results\<job>\sightings\sightings.tsv` gets one row per sighting:

| Sighting | What it is |
|---|---|
| `parked_shard` | A bin the solver set aside (at least `min_shard_mb`), with its reason; its contigs are kept in `sightings.fa.gz` |
| `qc_bin` | A checked bin that is not an in-scope algal genome: `alga_incomplete` (below `keep_tiers`), `non_algal_eukaryote`, `eukaryote_undetermined`, `host`, `mostly_not_eukaryote` |
| `orphan_organelle` | A plastid or mitochondrion with no nuclear bin paired: its genome was most likely too big, shallow or mixed to assemble |
| `at_ceiling` | A kept bin within 5% of its size ceiling, possibly cut short |

Each row carries size, contigs, N50, depth, tier, lineage, completeness and duplication where known, and two rough estimates: `est_genome_mb` (nuclear bp over completeness) and `gbp_for_20x` (sequencing of this sample that would give the organism 20x). `pilot_sightings.tsv` beside the report gathers all jobs and is refreshed with the report. Settings are in `[sightings]`.

## Where things go

| Path | Contents |
|---|---|
| `D:\…\pilot_summary.tsv` | One row per job: status, failed step and error, bins, QC tiers, placements, hours and peak RAM for assembly and binning. Rewritten after every job |
| `D:\…\results\<job>\` | `bins\kept_bins\`, solver manifest, `qc\host_screen.tsv` and `qc\host_screen.bins.tsv` (host-genome matches per contig and per bin, when `[host]` is set), `qc\euk_qc\` (summary, per-bin JSON, cleaned and organelle FASTA), `qc\organelles\` (`organelles.tsv`, `paired.tsv`, paired organelle FASTA), `placement\`, `ani\` (genome ANI per bin: `ani.tsv`, `ani_hits.tsv`, `params.json`) |
| `D:\…\logs\runner.log`, `logs\<job>\<step>.log` | Runner log, and each tool's full output with the exact command line |
| `D:\…\state\<job>.json` | Step status, attempts, times, facts, history |
| `D:\…\sra\` | Cached `.sra` files (small runs only) |
| `C:\AlgaePilot\scratch\<job>\` | Working files of the current and next job. Emptied after archiving |

Peak RAM is measured for the whole process tree of each step (Job Object accounting on Windows), so the first few jobs give the measured memory figure that plan section 7 risk 2 asks for. On Linux and macOS it is the peak of the step's own tool and the processes that tool waited for, not of other jobs. It starts from the runner's own memory at the moment the tool starts (the tool is a copy of the runner until it loads), so a very small step can show about the runner's size rather than its own.

When a step is redone, the old `results\<job>\` is first renamed to `results\<job>.old`. It is deleted only after the new folder is in place. If a file in the old folder is open (Excel, antivirus), the rename fails, the step fails, and the old results stay whole. A job's `.old` folder left by a crash is put back or deleted when the runner next starts; other folders in `results\` are never touched. If a stale `.old` cannot be deleted when a step is redone, it is renamed to `<job>.old.<date-time>` with a warning in the log, and the step goes on; delete that folder by hand later.

Job names must be unique, ignoring case: a duplicate shortlist row, or two co-assembly sets whose names become the same (`pond a` and `pond_a` both become `co_pond_a`), is refused. So is a co-assembly name ending in `.old` or `.partial` (the runner's own folder endings) or in a dot or space (Windows drops these).

### A read cap for each job

`[run] cap_gbp` is the ceiling for every job. A job can have a lower cap of its own (`readcap.py`), the first of these that applies:

1. `[run.job_cap_gbp]` in pilot.toml, one line per job: `SRR29605924 = 1.5` (or `co_<set> = 6` for a co-assembly, shared between its runs).
2. A positive `cap_gbp` column in the shortlist row.
3. **The depth target.** With `[run] target_cov = 40`, a job reads only the Gbp expected to give 40x of its dominant alga, from the shortlist's own estimate (`est_cov_10gbp`, the coverage at `gbp_used` Gbp). Never fewer than `depth_min_gbp` (1), rounded up to a quarter Gbp. A hot-spring run estimated at 400x in 10 Gbp reads 1 Gbp. Rows with no estimate, co-assemblies and the slices in `depth_target_skip_slices` (the positive controls) read to `cap_gbp`. `target_cov = 0`, the default, switches it off.

Nothing raises a job above `cap_gbp`. The cap is set when the job list is built, so the download follows it too: fewer reads are streamed, a run that would have been prefetched whole is streamed when its cap is well below its size (unless its `.sra` is already in the cache, which is then used, not downloaded again), and the scratch estimate shrinks. `python -m pilot_runner plan` lists each job's cap and where it came from. The assemble step's facts gain `job_cap_source` and `job_cap_note`, and `read_cap_gbp` in `pilot_summary.tsv` shows the cap used.

The memory cap below starts from the job's own cap. It can lower it further, and `min_cap_gbp` never lifts a job above its own cap. To give a finished or thin job more reads, raise its cap and run `reset --from fetch` for it; the assemble step warns when the reads on disk were downloaded for a lower cap than the job has now.

The depth target rests on STAT's estimate, which names the nearest reference and can be off in either direction, and it reads only what the dominant alga needs, so a second, rarer alga in the same sample gets less.

### Assembler memory cap

`bm-graph --max-ram-gb` is advisory: it sizes some buffers and switches k >= 31 to partitioned compaction, but nothing bounds the k=21 table and unitigs. On the batch 1 biocrust (SRR10948661, 10 Gbp) that step reached 61 GB against a 46 GB cap. So the `assemble` step keeps `[run] max_ram_gb` itself (`ramcap.py`), unless `ram_guard = false`:

1. **Read cap from complexity.** bm-graph logs `[table k=19] distinct D solid S` 6 to 16 minutes into a 10 Gbp run, well before the k=21 and k=31 tables where the peak comes. The runner predicts the peak commit as `max(2.75 x Gbp, 1.9 x Gbp + 43.6 x S^2)` GB, S in billions (refitted 2026-12-15 on six PC assemblies, the biocrust at 10 and 6.25 Gbp among them). Above `max_ram_gb x ram_target_fraction` (41.4 GB) it stops the run straight away and assembles again from the same reads at the largest read cap predicted to fit, never below `min_cap_gbp`. The count is kept in `D:\…\logs\<job>\ram_probe.json`, so a later attempt starts at that cap.
2. **Watchdog.** bm-graph's `[mem]` lines and the job object's peak commit are checked every second. Above `max_ram_gb` the run is stopped and repeated lower (`ram_backoff` x cap when no k=19 count was seen; otherwise the model, scaled up by what this sample actually used).
3. **Hard limit (Windows).** With `ram_hard_limit = true` the assembler's job object gets a commit limit of `max_ram_gb`. An allocation past it fails, bm-graph exits, and the runner treats it as step 2.

At most `ram_retries` restarts per attempt; a job that does not fit even at `min_cap_gbp` fails with a message that says so. Other assembler failures are not retried at a lower cap. The cap used is in the step's facts (`read_cap_gbp`, and `ram_attempts` when it changed) and in `pilot_summary.tsv` (`read_cap_gbp`). `{ram_target_gb}` is available in `[commands] assemble` for passing the target to the assembler instead of `{max_ram_gb}`.

### Adapter trimming (off by default)

With `[run] adapter_trim = true` the fetch step ends by trimming adapters with fastp
(`commands.trim`: adapters only, found from the pair overlap; no quality filter or poly-G trim).
The trimmed files replace the raw ones under the same names, so the assembler and every later
step read them as before, and when fetch-ahead is on the trimming runs while the previous job
assembles. The fetch facts record `trim_reads_with_adapter`, `trim_adapter_bases` and the bases
before and after. Single-end runs are not trimmed. Trimming changes the reads, so a trimmed
assembly is not comparable byte for byte with an untrimmed one; it is meant for samples whose
contigs end in Nextera read-through (FCS-adaptor, tool trials of 2026-12-22). Trial numbers:
`research/holiday-lanes/patches/lane05/README.md` in the project files.

To trim only the samples that need it:

- `adapter_trim = "auto"` runs `commands.trim` on the first `adapter_check_pairs` (200,000) read
  pairs of each paired run first, which takes a few seconds. The run is trimmed in full only when
  that check removes at least `adapter_trim_min_pct` (5) % of the bases. The fetch facts record
  `adapter_check` (`trim` or `no trim`), `adapter_check_pct` and the cut-off used, and the check's
  report is kept as `<acc>.adapter_check.json`.
- `adapter_trim_jobs = ["SRR31784488"]` trims the named jobs always, whatever `adapter_trim` says.

The 5 % cut-off rests on three samples only. SRR31784488 loses 14.5 % of its bases, and trimming
it cut assembly memory by 39 %. SRR7479581 loses 3.0 %, where the gain was small (5 % less time).
Coral SRR10571397 loses 0.2 %. Revisit it as more trimmed jobs come in.

On Windows, where fastp has no official build, set `commands.trim` to the cutadapt line in the
comment in `config.py` (cutadapt is installed with pip into the runner's Python).

## The results report

```
python -m pilot_runner report --config pilot.toml
python -m pilot_runner report --config pilot.toml --thresholds new_thresholds.json --out D:\Algae_Data\pilot\report_v2
```

It is also refreshed after every job, next to `pilot_summary.tsv`. It reads what each job archived (`results\<job>\qc\euk_qc\summary.tsv` from euk_qc, `results\<job>\placement\bins.tsv`, `placements.tsv` and `loci.tsv` from algae_markers, and `results\<job>\ani\ani.tsv` from genome_ani). For a job that failed after QC, the results still in scratch are used. It writes to `<data>\report\`:

| File | Contents |
|---|---|
| `pilot_report.html` | The roll-up: progress, HQ/MQ bins by novelty call, the novelty candidates, the positive controls, algal genomes by class, yield by slice and habitat, bins that need a human look, failed jobs, and the cut-offs used. Double-click to open |
| `pilot_report.md` | The same, as Markdown |
| `pilot_samples.tsv` | One row per job: status, bins per QC tier, organelle circles and how many organelles were paired with a nuclear bin, algal genomes, novelty candidates, genome ANI counts, the best bin and what it is, whether the shortlist's expected genus was found, hours and peak RAM |
| `pilot_bins.tsv` | One row per checked or placed bin, and per small bin the organelle track typed as an organelle (`kind` organelle_circle or organelle_fragment, with `organelle_type`, `organelle_kb` and `paired_bin`). Nuclear bins carry `paired_plastid_kb`, `paired_mito_kb` and `paired_organelles`. Also: QC tier, completeness, contamination (the duplication euk_qc's tier uses: raw since 18 Dec 2026), `duplication_raw` and `duplication_effective`, the nuclear rRNA found and missing, the `eukaryota_odb12` and EukCC scores when those steps ran (`reference_*`, `eukcc_*`), bp removed as foreign, chimera and host checks, 18S and plastid naming with identity, novelty and tree sister group and support, genome ANI to the closest published genome (`ani_call`, `ani`, `ani_af`, `ani_organism`, `first_genome`), the overall call, and flags |
| `controls_check.tsv` | One row per check on the positive controls: expected, observed, PASS / WARN / FAIL |
| `pilot_report.json` | All of the above |
| `pilot_dashboard.html` | The same results as charts (see below). Double-click to open; works offline |

**The dashboard.** `pilot_dashboard.html` is one file with the report's data inside it: no internet, no install, opens in Edge or Chrome on the PC. It shows tiles for the whole pilot (jobs finished, HQ and MQ bins, algal genomes, novelty candidates, first genomes, the positive-control verdict), then charts that follow a filter bar (slice, habitat, tiers, algal bins only, novelty candidates only, free-text search):

- *Genome quality*: completeness against contamination for every checked bin, with the MQ and HQ boxes.
- *Bins by call*: known species and each depth of novelty, stacked by tier.
- *Marker identity and the novelty cut-offs*: each bin's 18S (or rbcL, or plastid 16S) identity to its closest reference, over the cut-off bands the report used, so the bins a recalibration would move are visible.
- *Where each alga sits on the tree*: the placed bins on the PR2 taxonomy (supergroup to genus), each hanging from the deepest rank its identity supports; dashed branches are the lineages that could not be named lower, which is where the novelty is.
- *Genome-level check*: the ANI calls by tier; *Algal genomes by habitat*: yield per habitat and per finished sample.
- The positive controls, and a sortable bin table. Clicking any dot, bar or row shows every field of that bin.

It has a light and a dark theme, and "Open report…" (or dropping a file on the page) loads another `pilot_report.json`, for example one written with `--thresholds`. To make a page from a saved JSON without the config: `python -m pilot_runner.dashboard D:\Algae_Data\pilot\report\pilot_report.json --out dash.html`. To try it before real results exist, `python dryrun\dashboard_demo.py <folder>` writes a synthetic pilot (111 jobs from the real shortlist, made-up tiers, identities and calls, written with euk_qc's, algae_markers' and genome_ani's own writers and run through the real report); every page it makes says SYNTHETIC DATA at the top, its TSV files are named `SYNTHETIC_…`, and it refuses a folder that holds a real report.

**Positive controls.** The report judges the four slice E controls automatically against their reference genomes: genus recovered, QC tier, completeness, contamination, nuclear size, 18S and plastid naming, a known-species novelty call, and the organelles. The verdict is at the top of the report and from `python -m pilot_runner controls` (exit code 0 pass, 1 fail, 3 nothing finished yet, 5 no control selected). [`CONTROLS.md`](CONTROLS.md) is the checklist for the first run: smoke checks, what to watch on the first job, the expected values and tolerances, and what to do when a check fails.

**Novelty calls.** Each marker's call is worked out again from its best identity, with the cut-offs in `[report] novelty_thresholds` (or `--thresholds`), using algae_markers' own code: per algal group when the file has `by_group` sets, picked from the closest reference's lineage. With no file, the cut-offs placement itself used are applied again, read from each reference set's `meta.json` under `[place] refs` exactly as algae_markers reads them (so references built with the package defaults follow the current defaults). So a new calibration applies to finished jobs without placing them again. The call recorded at placement time is kept next to it (`*_novelty_recorded`). An identity within rounding (0.005) of a cut-off keeps the recorded call when the cut-offs are the placement-time ones, because `placements.tsv` rounds identities to two decimals. If algae_markers or the references cannot be read, the recorded calls are used and the report says so. The runner loads algae_markers once, so after updating it restart the runner (or run `report` by hand).

**QC tier with the 18S from placement.** euk_qc's HQ needs nuclear rRNA, found by the `rrna` and `rrna_links` commands when they are set. Without it, a bin that meets the HQ marker targets is MQ, with the reason "HQ markers, but no nuclear 18S/28S found …" (default rule) or "HQ markers, but nuclear rRNA missing: …" (`hq_rrna_rule = "all"`, the GSC MIMAG checklist's 18S, 28S and 5.8S, held for decision). When that is the bin's only reason, an 18S would complete the rule (always under the default; under "all" only when the 18S is the one type missing), and placement found an 18S on a contig euk_qc kept as nuclear (a locus in `loci.tsv` whose contig is in euk_qc's `<bin>.nuclear.fa`), the report grades it HQ and adds the reason "HQ: nuclear 18S found at placement". A partial 18S counts, as a partial barrnap hit does in euk_qc. An 18S on a contig euk_qc removed (bacterial, host, another eukaryote, short) does not count, and a bin without `<bin>.nuclear.fa` stays MQ. The tier counts, the controls and the dashboard all use this tier. euk_qc's own tier is kept in the `qc_tier` column of `pilot_bins.tsv`; `mag_submit` uses it, because a submission's quality and rRNA claims come from euk_qc. Optional commands `reference_markers` (an `eukaryota_odb12` scan) and `eukcc` (EukCC 2, Linux, over about 16 GB of RAM) add scores that are reported, never graded.

**The overall call per bin** is, in order: `rejected` (QC tier), `host` (the 18S is animal, land plant or fungus), `not_algal` (euk_qc), `known_species` when the genome ANI says so, `unplaced` (no marker could be named), otherwise the novelty. The novelty is the more conservative of the 18S and plastid calls, because a plastid-only gap is often a gap in the references. A **novelty candidate** is an HQ or MQ bin (`count_tiers`) whose call is a new species or deeper and that has a named 18S; a plastid-only novelty call is flagged `plastid_only_novelty` for review instead. **Organelle bins** get two more checks. A plastid 16S found on a contig whose proteins are mitochondrial (euk_qc typed it `mitochondrion`) and with no rbcL is the mitochondrial rRNA matched against plastid references, so it gives no plastid novelty and is flagged `plastid_16S_on_mitochondrion`. And the QC step's DIAMOND hits on the organelle contigs (`qc/diamond.tsv`) are read as protein loci: hits are grouped into protein loci (same contig and strand, overlapping by half the longer hit), and when 5 or more loci, and at least half of all loci, have a hit of 95% amino-acid identity or more to one taxon, the organelle is `organelle:known_species` and the basis names that taxid (flag `organelle_proteins_known_markers_novel` if the markers said otherwise); a few close loci only flag `organelle_protein_close_relative`, and a missing `qc/diamond.tsv` flags `organelle_protein_check_missing`. The `organelle_protein_*` columns give the counts. **Algal genomes** are HQ or MQ bins with evidence of being an alga (euk_qc's algal call, a plastid marker, or, with the calibrated algae_markers, an 18S or plastid lineage in an algal group; a heterotroph carrying a stolen plastid can therefore count, and its `nuclear_plastid_disagree` flag puts it in review) that are not called host, non-algal or rejected. A job reset and being redone shows its new scratch results once its QC has run again; until then the previous archive is shown.

**Genome-level check (ANI).** With `[ani] db` set, each HQ, MQ and LQ bin's nuclear contigs (euk_qc's `<bin>.nuclear.fa`, with bacterial, host and organelle contigs removed) are compared with the catalog of published algal genomes. A bin at 95% ANI or more over at least 25% of its length to a catalog genome is that species: its call becomes `known_species` whatever the markers say, it is not a novelty candidate, and if the markers had called it new it is listed for review (`ani_same_species_markers_novel`). The exception is a borderline ANI (94 to 96.5, flagged `ani_near_cutoff`, where the k-mer estimate can read about a point above skani): it does not overrule a marker novelty call; the bin stays a candidate and is listed for review (`ani_borderline_same_species`). The marker novelty stays in its own columns. A bin whose closest genome is related but below 95% (`new_species`) while the 18S says known species is listed for review too (`ani_new_species_markers_known`: the 18S may not separate the two). An algal HQ or MQ bin with no genome of its species in the catalog (`new_species` or `no_close_genome`, and no 95% match over part of it) is counted as a **first genome** of its species (per sample: the same species found in two samples counts twice), which is reported separately from novelty: most algal species have no published genome, so this usually means a first genome for a described species, not a new one. The report has a section with the counts by ANI call, the first genomes, and the bins of species with a published genome; ANI flags (`ani_near_cutoff`, `ani_partial_match_at_species_level`, `ani_two_species_at_95`, `ani_low_assessed_fraction`) put a bin in review. A `not_assessed` bin (under half of it in contigs long enough to assess) has no ANI call, so it is flagged `ani_low_assessed_fraction`. `[ani] min_ani`, `min_af` and `tiers` change the rule and which bins are compared. After the catalog grows (for example PhycoCosm genomes added by hand), `python -m pilot_runner ani --config pilot.toml --redo` checks the finished jobs again. The check is optional: if it fails (for example the catalog folder is missing), the job still finishes, the error is in its state file (`ani_error`), and `pilot_runner ani` fills it in later. `pilot_runner ani` runs only while the runner is stopped (it takes the same lock), and a back-filled result is kept when a job is archived again with its QC unchanged.

**Second opinion from skani (optional, off by default).** Near 95% genome_ani's k-mer ANI can read 1 to 2 points above skani on real sister species (`research/holiday-lanes/review/genome_ani.md`), so a near-cutoff `known_species` can hide a new species. With `[ani] skani_check = true` and `[ani] skani_genomes` set to a folder on the scratch drive, the place step then runs `python -m genome_ani skani-check` on the bins flagged `ani_near_cutoff`: pyskani (`pip install pyskani`, which has a Windows wheel) re-measures each against its closest references, which are downloaded from NCBI once into that folder and reused. The result is `ani\skani_check.tsv`, archived beside `ani.tsv`, and one review flag per checked bin: `skani_says_new` (genome_ani said known species, skani reads under 95% or under 25% of the bin), `skani_says_known` (the reverse) or `skani_unchecked` (no reference sequence, or pyskani missing); `skani_agrees` adds nothing. **It changes no call, tier, novelty or first-genome count**: deciding which tool wins is a separate step. A failure is logged in the job's state (`skani_error`) and the ANI result stands.


The TSV files open in Excel (they carry a UTF-8 byte-order mark so taxon names show correctly). Excel locks a file it has open, so close it before the next job finishes, or the report waits for the next refresh (the runner carries on either way).

## Tests

```
pip install pytest
python -m pytest
```

115 tests in all, about 40 seconds, with stand-in tools (`tests/fake_tools`, `tests/fake_pkgs`) that write tiny synthetic reads, graphs and bins. They cover a full run of four jobs including a co-assembly; the download-ahead order; a failed step and `--retry-failed`; an interrupted step; deleted scratch; a network outage that is waited out and one that is too long; a hung tool hitting its time limit; a disk shortage that is waited out and one that is not; failed jobs freeing their scratch; download-ahead limited to one job; a corrupt state file; a file Windows will not release, which fails one job but not the batch; a retry after a late failure that keeps the assembly; failed jobs' scratch reclaimed when short; the stop after repeated failures at one step; a second runner; the `STOP` file; and the runner process being killed hard (like a power cut) and by Ctrl+C, then resumed. Nine cover the host screen in `qc` with the real `host_filter`: hosts picked by default, habitat and job (co-assemblies take their runs' habitats), a coral contig found and the alga left alone, no screen when no host is set, a missing sketch failing the step, and bad `[host]` settings. Twenty more cover the results report, on synthetic euk_qc and algae_markers output written with those packages' own TSV writers, so a renamed column or a change in how lists and empty values are written breaks a test here first: per-bin calls (known species, conservative novelty, host, rejected, unplaced, organelle circle), per-sample rows (including a failed job read from scratch and a job not started), the roll-up, calibrated, per-group and reference-set cut-offs changing calls, rounding at a cut-off, plastid-only novelty, what counts as an algal genome, QC flags in review, a job being redone, bad threshold files, the refresh after each job never stopping the batch, and the command line. Twenty-four more cover the positive-control checks: a full batch with one pass, one warning, one failure (a split *Chlamydomonas*) and the skipped single-end run; a failed job; a known alga called novel; the wrong genus and RAM over the limit; *Microchloropsis* counting as *Nannochloropsis*; a diatom whose 18S stops at class, and a named bin preferred to a better class-only one (but not for *Nannochloropsis*, where tier comes first); an 18S name above the class warning; the plastid circle that fits chosen among several; an MQ bin held back only by the missing rRNA graded HQ once placement found its 18S on a contig euk_qc kept (a partial one too), and not otherwise (no 18S, another reason, the 18S on a removed contig, no `<bin>.nuclear.fa`); a unique temporary name for each report write, removed when the write fails; overrides and bad override files; the command's exit codes; and the expected values matching the shortlist. Three more cover the completeness scanner: `[commands] markers` running the real `euk_qc scan-markers` (with a stand-in for the `bm-scg` scanner) and the real euk_qc, so every bin gets a completeness instead of `unscored`, including with an older `markers_format = "generic"` setting; and what `check` reports about the scanner and its lineage sets. Six more cover the organelle track: a circle typed and paired in the full run, a linear organelle bin typed and placed, the track switched off, organelles paired outside the bin counting for the control's plastid and mitochondrion checks, an unpaired circle's length checked, an in-bin plastid plus a paired duplicate still passing, and a job with only organelles reported. Sixteen cover the genome ANI check: the report combining it with the marker calls on ani.tsv files written by genome_ani's own writer (a marker novelty overridden by a genome at 95%, a borderline ANI that does not overrule it, a first genome, a partial match that is not one, a host bin, a failed job read from scratch, the 18S saying known where the genome says another species, no ANI at all), bad `[ani]` settings, which FASTA is compared (cleaned nuclear contigs; whole bins only without euk_qc FASTA), and with the real genome_ani: the `place` step comparing a bin with a small catalog and archiving the result, the back-fill command (skipping jobs already done, `--redo`, a broken catalog leaving the old result, refused while the runner works), a back-filled result kept through a new archive and dropped when QC is redone, and a failing check leaving the job finished. Five cover the dashboard: the report writes it with its own data inside, a broken dashboard never stops the other report files, text that could break out of the page's script is escaped, `python -m pilot_runner.dashboard` writes one from a saved JSON, and the synthetic demo runs twice into one folder. CI runs them on Windows and Linux.

The `qc` and `place` steps were also run once by hand with the real `euk_qc` (PR 1) and `algae_markers` (PR 3, with BLAST+, MAFFT and FastTree and its small PR2 test reference) on a synthetic bin carrying *Ostreococcus tauri* 18S and plastid 16S. Placement named it *Ostreococcus*, known species.

## Not tested, to check on the first real job

- `bm-graph` and the solver were stand-ins. The real argument names in the Windows port, whether they accept an existing empty `--out` folder, and the name of the bins folder (`kept_bins`) need confirming on the first positive control.
- The sra-tools commands follow their documented options but were not run here (NCBI is not reachable from the build machine). Watch the first streamed run: `fastq-dump -X` takes the first N spots of the run, not a random sample, which is also what `bm-graph --max-bases` does.
- Single-end runs (one in the shortlist) are skipped until `[commands] assemble_single` is set; they are picked up on the next start once it is.
- Contig names must be unique across the bins of one sample for the DIAMOND step, which is true of the solver's output as far as I know.
