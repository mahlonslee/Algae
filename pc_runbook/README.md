# PC runbook: from the package 3 merge to the first pilot batch

Everything queued on the Windows PC (AMDTRPC, Threadripper 2970WX, 64 GB) behind the package 3 review checks, in order, with one resumable driver, [`run_pc.ps1`](run_pc.ps1). Native Windows only.

The driver remembers each finished step in `C:\LLM Projects\Algae_ID\work\runbook\done\`. After a crash, a restart or a stop at a checkpoint, run the same command again: finished steps are skipped and the step that was cut off is redone. The long solver test matrix remembers each run separately, and an assembly that was cut off is redone from scratch. The driver stops with exit code 2 at every point that needs Dan, prints what to do, and writes it to `work\runbook\NEXT.txt`. It never merges without the switch that says the review passed, and it never starts the full 111-run pilot.

## The order

| # | Step | Track | What happens | Time | Stops for Dan when |
|---|---|---|---|---|---|
| 1 | `merge-fix` | solver | Merge `algae/wp3-merge` (package 3 with review items A to D) into `windows-port` in `mag-research`, rebuild the crates, `cargo test` | minutes | The review has not passed yet: rerun with `-MergeFixApproved` |
| 2 | `wp4-branch` | solver | Branch `algae/wp4-ceiling`, add the three new test tiers (below), extract *A. thaliana* chromosome 1 | seconds | |
| 3 | `wp4-baseline` | solver | Package 3 baseline on the same commit, before the patch: unit tests, T6/T6s switch off, six tiers at 45 Mb, ten tiers with `--algae` | about half a day (T5e and T9 assemble here) | |
| 4 | `wp4-apply` | solver | `git am -3 patches\wp4_ceiling.patch`, rebuild (ABI 9), `cargo test` | minutes | The patch does not apply |
| 5 | `wp4-tests` | solver | The plan's S runs first, then P1 to P5, M1, M2 at 150 and 200 Mb (P1 and P2 also at 45 and 80) | about 2 days, unattended | S1, S2 or S4 fails (checked before the two-day matrix): do not merge |
| 6 | `wp4-evaluate` | solver | [`wp4_check.py`](wp4_check.py) scores every check, picks 200 Mb only if P1, P2, P4, P5, M1 and M2 all pass at 200, else 150, and applies the exit test | seconds | The exit test fails: do not merge |
| 7 | `wp4-h1` | solver | H1: T7 once at the chosen value | about 1 h | H1 fails |
| 8 | `wp4-finish` | solver | Writes 200 Mb into `--algae` if chosen, commits `results\wp4_results.md`, exports `work\runbook\wp4_review\` (patches plus results) | seconds | |
| 9 | `wp4-merge` | solver | Merge `algae/wp4-ceiling` into `windows-port`, rebuild | minutes | Always, first time: send `wp4_review\` to an independent review session (Dan's rule), then rerun with `-Wp4ReviewPassed` |
| 10 | `tools` | prep | sra-tools, DIAMOND, BLAST+, MAFFT, FastTree (official Windows builds, same sources as the CI dry run) into `C:\bio`, added to the user PATH | 10 min | |
| 10a | `pydeps` | prep | pytest and pyhmmer into the solver's `.venv` (pyhmmer confirms the completeness scanner's hits) | 1 min | |
| 10b | `qc-db` | prep | `euk_qc\scripts\build_qc_db.ps1 -PlanOnly`, then the build: `D:\Algae_Data\db\algae_ref.dmnd`, `taxdump\`, `organelle_subjects.tsv` (12 to 25 GB, about twice that at peak) | a few hours, mostly download | |
| 11 | `pr2-refs` | prep | Download PR2 5.1.0, `algae_markers build-ref` into `D:\Algae_Data\db\marker_refs` | 5 min | |
| 12 | `rbcl-build` | prep | `algae_markers build-rbcl-ncbi` | about 1 h, network-bound | No NCBI e-mail given: rerun with `-NcbiEmail` |
| 13 | `rbcl-calibrate` | prep | `algae_markers calibrate --marker rbcL` (resumes with `--reuse-trials`) | a few hours | |
| 14 | `rbcl-apply` | prep | Rebuild the rbcL reference from the downloaded records with the calibrated cut-offs | minutes | |
| 14a | `pilot-toml` | prep | Copies [`pilot.pc.toml`](pilot.pc.toml) to `pilot_runner\pilot.toml`, only if there is none yet | seconds | |
| 15 | `host-sketches` | prep | `host_filter\hosts\prepare_hosts.py run`: downloads (about 2.9 GB) and sketches the 22 host genomes and writes the `[host]` tables into `pilot.toml` itself, with a backup | about 1.5 h | |
| 15a | `genome-ani` | prep | `genome_ani catalog`, then `fetch` (download and sketch one published genome per algal species from NCBI, resumable), then sets `[paths] genome_ani_src` and `[ani] db` in `pilot.toml` with a backup. Failed genomes get one automatic retry; if no more than 10 (or 2% of the catalog) still fail they are left out with a warning; more than that stops the step as a likely NCBI outage. Genomes left out are counted in the done marker (`ani_failed`), so they cannot block the pilot | hours, mostly download (NCBI zips are about a third of the genome size) | |
| 16 | `pilot-config` | pilot | Checks that every database, sketch, lineage folder and command `pilot.toml` names exists ([`helpers\check_pilot_toml.py`](helpers/check_pilot_toml.py)) | seconds | Something is missing |
| 17 | `smoke` | pilot | CONTROLS.md section 1: runner tests, the dry run, `bm-graph --help` has the flags the runner passes, `pilot_runner check`, `plan --slice E` lists the four controls | 10 min | `bm-graph` flag names differ: fix `[commands] assemble` |
| 18 | `batch-4a` | pilot | `pilot_runner run --slice E`: the positive controls | about 10.5 h | Three controls in a row fail at one step (runner exit code 4) |
| 19 | `controls` | pilot | `pilot_runner controls` | seconds | A control fails: CONTROLS.md section 4 |
| 20 | `estimate` | pilot | `estimate.py --summary` with the measured hours and RAM: `work\runbook\pilot_estimate_measured.csv` | seconds | |

After step 20 the go or no-go is Dan's (CONTROLS.md section 5). The full run is `python -m pilot_runner run --config pilot.toml`, started by hand.

## Running it

Once, to get this repo onto the PC (the old `algae-plan` clone is on another branch and is left alone):

```
cd "C:\LLM Projects\Algae_ID"
git clone https://github.com/mahlonslee/Algae Algae
cd Algae\pc_runbook
powershell -ExecutionPolicy Bypass -File .\run_pc.ps1 -List
```

The driver runs `git pull` on this repo at every start, so later fixes arrive by themselves.

**Two windows, to save days.** The prep track (steps 10 to 15) does not touch the solver. It is mostly downloads, and its CPU-heavy parts (calibration, sketching) run at below-normal priority with 8 threads. Start it now, while the package 3 checks finish:

```
powershell -ExecutionPolicy Bypass -File .\run_pc.ps1 -Track prep -NcbiEmail you@example.org
```

and the solver track in a second window once the package 3 review passes:

```
powershell -ExecutionPolicy Bypass -File .\run_pc.ps1 -Track solver -MergeFixApproved
```

Each step takes a lock, so the two windows can never run the same step twice. If a P1 wall-time check fails by a small margin while the calibration was running beside it, redo that run alone with `-Redo wp4_pos150__T4` (label and tier, as in the table below). That reruns only that run, then evaluates again. `-From wp4-tests` would redo the whole two-day matrix.

The QC database download and the host downloads come from ftp.ncbi.nlm.nih.gov and figshare, so the prep track also needs the internet for a few hours.

When both tracks are done, and the two other threads' outputs are in `pilot.toml`:

```
powershell -ExecutionPolicy Bypass -File .\run_pc.ps1 -Track pilot
```

`powershell -ExecutionPolicy Bypass -File .\run_pc.ps1` with no track runs everything in the table's order, stopping at the first checkpoint.

| Option | Meaning |
|---|---|
| `-List` | Show every step and whether it is done |
| `-Track solver / prep / pilot / all` | Which steps (default all) |
| `-Step NAME` | Run only this step |
| `-From NAME` | Forget this step and every later step of its track (including every run they made), then run |
| `-Redo LABEL__TIER ...` | Redo single package 4 test runs, then evaluate again |
| `-PilotWithoutWp4` | Dan's call only: let the pilot track start on `windows-port` without package 4 |
| `-MergeFixApproved` | The package 3 review passed: allowed to merge `algae/wp3-merge` |
| `-Wp4ReviewPassed` | The independent package 4 review passed: allowed to merge `algae/wp4-ceiling` |
| `-NcbiEmail`, `-NcbiApiKey` | For the rbcL download. Masked as `***` in the step logs, but the session transcript records the command line, so pass the API key as the environment variable `NCBI_API_KEY` (`$env:NCBI_API_KEY = '...'` before starting) rather than as a parameter |
| `-Threads` (24), `-PrepThreads` (8) | Threads for the solver tests and pilot, and for the side jobs |

Logs: `work\runbook\logs\<step>.log` (every command with its full output) and a transcript of each session. Each solver run also appends its row to `mag-research\results\solver_changes_log.tsv` as before.

## CPU load limit (Dan, 2026-12-13)

Keep the PC at about 25% of the CPU (12 of 48 threads) in normal running, and at most 50% (24 threads) when the speed is worth it. Never push all cores and threads to 100%: no 48-thread runs and no full-load stress tests. `[run] threads = 24` is the ceiling for every step (assembler, solver, DIAMOND, scanners). Running two jobs side by side means splitting those 24, for example 12 each, one on each memory-attached die (logical CPUs 0 to 11 and 12 to 23). Timing tests compare 12 and 24 threads only.

## Before batch 4a, by hand

These need an administrator window or Dan's judgement, so the driver does not do them:

- Microsoft Defender exclusions, in an administrator PowerShell: `Add-MpPreference -ExclusionPath 'C:\AlgaePilot','D:\Algae_Data','C:\bio','C:\LLM Projects\Algae_ID\work'`
- Pause Windows Update for the batch, or set up `python -m pilot_runner autostart --config pilot.toml`.
- Close other programs: the assembler is capped at 46 GB and waits for 48 GB to be free.
- Decide on the single-end control ERR10493237 (CONTROLS.md section 1). By default it is skipped and the verdict counts three controls.

## Package 4 test runs

All runs go through `mag-research\tools\algae\run_tiers.py` exactly as the package 3 runs did, with the same environment as `work\wp3\env3.sh` (crates built in place in `mag-research\crates`), `--algae --set euk_markers=true --set euk_busco_dirs=<the three odb12 sets>`, plus:

| Label | Tiers | Extra | Used by |
|---|---|---|---|
| `wp4_base_off` | T6, T6s | no `--algae` | S1 baseline |
| `wp4_base_algae45` | T1, T2, T3a, T3b, T3s, T5 | `max_genome_bp_euk=45e6` | S2 baseline |
| `wp4_base_algae` | T1, T2, T3a, T3b, T3s, T4, T5, T5e, T9, T7 | (package 3's blunt 150 Mb) | "unchanged" baselines, P1 time, M2 memory, P4 record, H1 |
| `wp4_S1_off` | T6, T6s | no `--algae` | S1 |
| `wp4_S2` | T1, T2, T3a, T3b, T3s, T5 | `max_genome_bp_euk_pos=45e6` | S2 |
| `wp4_pos45`, `wp4_pos80` | T4, T5 | `max_genome_bp_euk_pos=45e6 / 80e6` | P1 (recorded), P2 |
| `wp4_pos150`, `wp4_pos200` | T4, T5, T5e, T9, T1, T2, T3a, T3b, T3s, T4d | `max_genome_bp_euk_pos=150e6 / 200e6` | P1 to P5, M1, M2, S3 |
| `wp4_S3_py` | T1, T3a, T4 | `max_genome_bp_euk_pos=150e6 --backend python` | S3 |
| `wp4_h1_<value>` | T7 | the chosen value | H1 |

S4 runs the solver's unit and parity tests before and after the patch with [`unit_tests.py`](unit_tests.py): the same seven modules as `work\wp3\tests.sh`, but through pytest, so package 4's `test_soup_trigger_follows_ceiling` (it takes pytest's `capsys`) runs instead of being skipped. pytest is installed into the solver's `.venv` if it is missing.

The three new tiers are in [`wp4_tiers.json`](wp4_tiers.json) and are committed into `tools\algae\tiers.json` on `algae/wp4-ceiling` only:

| Tier | Plan test | Reads |
|---|---|---|
| T4d | M1, depth stress | *C. reinhardtii* 60x, *E. coli* 60x, *B. subtilis* 25x, *P. aeruginosa* 10x, about 7 Gbp |
| T5e | P3, equal-depth host | T1's reads plus *A. thaliana* 30x |
| T9 | P4, marker-poor soup | *O. tauri*, *O. lucimarinus*, *C. reinhardtii*, *N. oceanica*, *P. tricornutum*, *A. thaliana* chromosome 1, each at 3x, plus the three T4 bacteria at 10x |

One change from the plan: P4 asked for "the T6 bacteria", but T6 is a real gut mock with no reference genomes on the PC, so its bins cannot be scored. T9 uses the three T4 bacteria instead, whose references are on D:. All references are already on the PC; nothing new is downloaded for package 4.

How `wp4_check.py` reads each check: bins are compared by the `bins_sha` that `run_tiers.py` logs (S1, S2, S3); "unchanged" is within 0.5 points of completeness and purity for every nuclear reference against `wp4_base_algae`; "confirmed" is the solver's `[ceiling] ... confirmed=True` line for the best bin; a bin's size is its 31-mer count from `ref_score.py`; P2 must pass at all four settings. The table goes to `work\runbook\wp4_results.md` and the decision to `wp4_choice.json`.

## Pieces from other threads

The driver calls these scripts. Until their pull requests are merged, `qc-db` and `host-sketches` are skipped with a warning (not marked done), so the rest of the prep track still runs; the next run picks them up after its `git pull`.

| What | Step | Pull request |
|---|---|---|
| QC protein database (DIAMOND), taxdump and organelle list: `euk_qc\scripts\build_qc_db.ps1` | `qc-db` | 19 |
| Completeness scanner: `euk_qc scan-markers`, already set as `[commands] markers` in `pilot.pc.toml` with the chlorophyte and stramenopile odb12 sets on D: (not eukaryota_odb12, which the solver bins with) | checked by `pilot-config` and `pilot_runner check` | 17 |
| Host genomes: `host_filter\hosts\prepare_hosts.py`, which writes `[host]`, `[host.sketches]`, `[host.by_habitat]` and `[host.by_job]` itself | `host-sketches` | 15 |
| Published algal genomes for the novelty check: `python -m genome_ani catalog`, `fetch`, `info` (PR 20), then `helpers\set_ani_toml.py` | `genome-ani` | 15a |

## Fixes made with this runbook

- `pilot.example.toml`: the `bin` command lacked `--set euk_busco_dirs=...`. `--algae` turns on the eukaryote rejoin, and `run.py` exits with "euk_join needs --set euk_busco_dirs" without it, so every `bin` step would have failed. `euk_markers=true` is now set explicitly too, so the package 4 gate can confirm a bin.
- `pilot.pc.toml`: the PC's real paths, the completeness scanner command, and the three QC database paths. The example assumed the crates and solver in `C:\LLM Projects\Algae_ID\crates` and `...\python`; they are under `mag-research\`. The marker HMMs are `pfam_prok.hmm.gz` and `tigrfam_prok.hmm.gz`, the ones the solver tests use.
- CONTROLS.md: the runner's tests need `set PYTHONPATH=src`, and the solver command check now names `euk_busco_dirs` and package 4.

## Checked, and not checked

An independent review found that Windows PowerShell 5.1 would have broken the inline Python the first version passed with `-c` (5.1 does not escape the `"` inside it). All of that Python is now in [`helpers/`](helpers/), and no argument to a program contains a `"`. The review also caught two scoring rules that could fail a working package 4: P2 and P3 now compare only the *O. tauri* bin with the baseline, as the plan says. Its other findings are fixed too:
- The driver never switches branches over uncommitted work, and it commits only its own files.
- Rows run from a dirty tree do not count.
- The patch is found anywhere on the branch.
- Bin sizes are real lengths, not k-mer counts.
- An assembly is redone only when it was cut off.
- The S checks run before the two-day matrix.
- `-Redo` was added.

Checked in the cloud with PowerShell 7 on Linux, against a stand-in `mag-research` git repo, a stand-in `run_tiers.py` and a stand-in patch:
- The script parses.
- The solver track runs from the merge checkpoint through the review checkpoint and the final merge.
- After a failed run the driver resumes, skips every finished run, and redoes a cut-off assembly (only that one).
- A solver failure after a good assembly does not reassemble.
- A broken S1 stops before the P runs.
- `-Redo` redoes one run.
- A failure at 200 Mb picks 150 Mb and leaves `--algae` alone.

`wp4_check.py`, `unit_tests.py` and the helpers ran for real there. The pilot runner's 86 tests still pass, and `pilot.pc.toml` loads with the runner's own config reader.

Not checked:
- Windows PowerShell 5.1 itself.
- The real downloads (NCBI and the tool sites are blocked in the cloud).
- The real `git am -3` of the package 4 patch onto the merged `windows-port`.
- Any real solver or pilot run.

The first real run of each step is the test.
