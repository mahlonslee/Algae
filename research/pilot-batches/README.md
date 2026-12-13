# Pilot download batches

The pilot's 113 runnable jobs (110 shortlist runs plus 3 co-assemblies; the single-end control is skipped) split into 13 batches by habitat and difficulty, so each can be approved and started on its own once the positive controls pass. Written 2026-12-13, before any pilot job has run; the hours come from [the pilot forecast](../pilot-estimate/README.md) and are an order of magnitude until the controls give measured numbers.

Every job sits in exactly one batch. Running all 13 is the same work as one full `pilot_runner run`, just in pieces with a check between them. The runner skips finished jobs, so a batch that stops can simply be started again.

## The batches

| # | Batch | Jobs | Hours (range) | Download | Added to D: | Peak RAM | Near RAM cap | Start when |
|---|---|---|---|---|---|---|---|---|
| 0 | Positive controls (slice E) | 3 | 11 (7 to 19) | 18 GB | 1 GB | 28 GB | 0 | Now planned as runbook step 18 |
| 1 | Memory probe: a soil and a biocrust sample | 2 | 11 (7 to 19) | 13 GB | 9 GB | 44 GB | 2 | Controls pass |
| 2 | Acid hot springs, plus the hot-spring co-assembly | 9 | 30 (19 to 53) | 51 GB | 23 GB | 28 GB | 0 | Controls pass |
| 3 | Marine plankton I: *Ostreococcus*, *Micromonas* | 16 | 66 (41 to 117) | 91 GB | 22 GB | 35 GB | 0 | Any time after 2 |
| 4 | Marine plankton II: *Bathycoccus*, diatoms, *Aureococcus* | 16 | 64 (39 to 114) | 89 GB | 44 GB | 35 GB | 0 | Any time after 2 |
| 5 | Freshwater lakes and rivers, plus the river co-assembly | 12 | 46 (29 to 83) | 68 GB | 19 GB | 35 GB | 0 | Any time after 2 |
| 6 | Hypersaline ponds and lakes, plus the hypersaline co-assembly | 11 | 43 (26 to 76) | 62 GB | 44 GB | 35 GB | 0 | Any time after 2 |
| 7 | Snow, ice, polar sea and a bloom | 8 | 28 (17 to 50) | 37 GB | 10 GB | 35 GB | 0 | Any time after 2 |
| 8 | Lichens, biocrusts and soil | 8 | 32 (19 to 57) | 36 GB | 36 GB | 44 GB | 2 | After the memory probe |
| 9 | Wastewater and culture ponds | 11 | 52 (32 to 92) | 58 GB | 26 GB | 44 GB | 9 | After the memory probe |
| 10 | Symbiont hosts that fit in RAM | 8 | 28 (17 to 51) | 30 GB | 12 GB | 44 GB | 4 | After the memory probe |
| 11 | *Emiliania* | 6 | 28 (17 to 49) | 36 GB | 16 GB | 44 GB | 2 | **After the 150 or 200 Mb decision** |
| 12 | Coral and jellyfish host libraries, at a 3 Gbp cap | 3 | 8 (5 to 14) | 5 GB | 2 GB | 20 GB | 0 | Last |
| | **All** | **113** | **447 h, about 19 days** (275 to 796 h) | **593 GB** | **265 GB** | | | |

"Hours" is the forecast for the whole batch running day and night, including the first job's download (later downloads overlap the job before). "Added to D:" is the `.sra` cache (upper figure) plus results. "Near RAM cap" counts jobs forecast within 15% of the 46 GiB limit. Every batch fits comfortably on the 150 GB of free NVMe the plan asks for: scratch peaks per job, not per batch.

The job list of each batch, with habitat, genus, hours and RAM for every job, is in [pilot_batches.csv](pilot_batches.csv).

## Why this order

- **Batch 1 is a memory probe.** The forecast's biggest unknown is RAM on complex samples at 10 Gbp. Two high-complexity samples (rank 36, soil; rank 68, biocrust) answer it in one night. If either peaks above about 42 GB, set `cap_gbp = 8` in `pilot.toml` for batches 8 to 11, the ones with jobs near the cap, and back to 10 afterwards.
- **Batches 2 to 7 are the safe bulk.** Low and medium complexity, nothing near the RAM cap, and every dominant alga under 120 Mb, so the 150 or 200 Mb decision does not touch them. Hot springs go first: the simplest samples and the highest expected yield, which makes a good first check of real results after the controls. Batches 3 to 7 can go in any order.
- **Batches 8 to 10 are the hard samples.** High complexity, 15 of their 27 jobs forecast within 15% of the RAM cap. Close other programs while they run.
- **Batch 11 waits for the genome size limit.** All six *Emiliania* runs (ranks 49, 50, 83, 85, 101, 103) are held back. Its genome is about 168 Mb, so at a 150 Mb limit it would be cut into pieces; run them once package 4 has picked 150 or 200 Mb and `--algae` holds the choice. Nothing else in the pilot is affected by that decision.
- **Batch 12 runs last, at a lower cap.** The three *Symbiodinium*-bearing coral and jellyfish host libraries (ranks 104, 105, 107) are forecast at 53 GB at 10 Gbp, over the limit. They are in the pilot for organelles only, which are high-copy, so 3 Gbp is enough. The cap is one global setting: set `cap_gbp = 3`, run the batch, and set it back to 10. The runner reads the cap when it starts, and finished jobs are not redone.

A few placements to know about: rank 57 (labelled freshwater) runs with the hypersaline batch because it is a member of that co-assembly; ranks 101 and 103 are host libraries in slice D but go with the other *Emiliania* in batch 11; ranks 58 and 59 (*Auxenochlorella*, habitat "other") go with the lichens and soils, their nearest relatives in the shortlist. Each co-assembly runs at the end of its habitat's batch.

## Running a batch

In PowerShell on the PC, once per window (the same paths and environment the runbook uses for batch 4a):

```powershell
cd "C:\LLM Projects\Algae_ID\Algae\pilot_runner"
$env:PYTHONPATH = "$PWD\src"
$mafft = (Get-ChildItem C:\bio\mafft -Recurse -Filter mafft.bat | Select-Object -First 1).DirectoryName
$env:PATH = "C:\bio\bin;$mafft;$env:PATH"
$PY = "C:\LLM Projects\Algae_ID\.venv\Scripts\python.exe"
```

Then preview a batch with `plan` and start it with `run`. The commands for each batch:

```powershell
# 1  Memory probe
& $PY -m pilot_runner run --config pilot.toml --only SRR35626486 SRR10948661

# 2  Acid hot springs
& $PY -m pilot_runner run --config pilot.toml --only SRR29605924 SRR29605852 SRR29605939 SRR31784488 SRR12886061 SRR32674778 SRR31784489 SRR32674777 co_PRJNA1233604_hotspring

# 3  Marine plankton I
& $PY -m pilot_runner run --config pilot.toml --only SRR32280984 ERR519459 SRR31273369 DRR671378 SRR36238595 SRR31273376 SRR37317517 SRR18653131 ERR5037032 SRR25194341 SRR25194340 DRR1252888 DRR1252907 ERR14230693 SRR27215042 SRR34521152

# 4  Marine plankton II
& $PY -m pilot_runner run --config pilot.toml --only SRR9019639 ERR9649135 SRR6978760 SRR39457552 ERR16844424 SRR34712903 SRR39457499 SRR5821676 SRR7149136 ERR16864546 SRR30207564 SRR30207570 SRR32281493 ERR14025370 SRR8436650 SRR27010094

# 5  Freshwater
& $PY -m pilot_runner run --config pilot.toml --only SRR28595296 SRR28595300 SRR31615982 SRR31615984 SRR31615985 SRR28595301 SRR31615986 SRR35829883 SRR26937391 SRR26937392 SRR36721154 co_PRJNA530373_river

# 6  Hypersaline
& $PY -m pilot_runner run --config pilot.toml --only SRR37523376 SRR30872635 SRR37523348 SRR30872636 SRR37523393 SRR30872630 SRR12693547 SRR37523337 SRR37523336 SRR6207159 co_PRJNA1403615_hypersaline

# 7  Snow, ice, polar sea and a bloom
& $PY -m pilot_runner run --config pilot.toml --only SRR28961167 SRR28961090 SRR25779822 SRR27813638 SRR40934175 SRR35089875 ERR3589557 ERR4691597

# 8  Lichens, biocrusts and soil
& $PY -m pilot_runner run --config pilot.toml --only SRR30785880 ERR17020206 ERR17020203 SRR11456919 SRR11456920 SRR10948652 SRR28386224 SRR28386221

# 9  Wastewater and culture ponds
& $PY -m pilot_runner run --config pilot.toml --only SRR12659121 SRR12659117 ERR15116696 SRR10346177 SRR40146098 SRR26907547 SRR26907541 SRR12659325 SRR12659328 SRR12659335 SRR12659326

# 10 Symbiont hosts
& $PY -m pilot_runner run --config pilot.toml --only SRR40544579 SRR40544585 SRR40544580 SRR10694906 SRR10694917 DRR345594 SRR5052276 SRR24739291

# 11 Emiliania: only after the 150 or 200 Mb decision is in --algae
& $PY -m pilot_runner run --config pilot.toml --only ERR4352672 ERR4352666 SRR35089895 ERR4691688 SRR41519542 ERR15610487

# 12 Coral and jellyfish hosts: set cap_gbp = 3 in pilot.toml first, back to 10 after
& $PY -m pilot_runner run --config pilot.toml --only SRR10386858 SRR10386857 SRR10571397
```

To print one batch with its numbers, its caveat and both commands (`plan` and `run`), or to redo the table from the measured forecast after the controls (runbook step 20):

```
python research/pilot-batches/batches.py --batch 3
python research/pilot-batches/batches.py --estimate "C:\LLM Projects\Algae_ID\work\runbook\pilot_estimate_measured.csv"
```

The script stops if a shortlist refresh leaves a job in no batch or in two. Standard library only.

## Between batches

- `& $PY -m pilot_runner status --config pilot.toml` shows where every job stands; the results report refreshes after each job.
- `& $PY -m pilot_runner run --config pilot.toml --only <same list> --retry-failed` gives a batch's failed jobs another go.
- To stop cleanly mid-batch, create an empty `STOP` file in `D:\Algae_Data\pilot`.
- Batch 1's peak RAM decides `cap_gbp` for batches 8 to 11 (above).
