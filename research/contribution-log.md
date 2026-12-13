# Contribution log

What D. Slee put into the project each period, kept short for planning later projects. Scientific and software credit is in [CREDITS.md](../CREDITS.md).

| Period | Contributor | Owner's time | Plan usage (app, desktop and web) | Included API credit used | Active compute (hours, by where it ran) |
|---|---|---|---|---|---|
| Dec 2026 | D. Slee | About 5 h to 13 Dec (estimate, likely low) | Claude Max 5x. Share on this project: to be filled in after the month ends. To 13 Dec: 600.6M tokens over 31 threads (about $300 at API list prices, a rough estimate); whole-account weekly limit for the week to 14 Dec: 60% all models, 43% Fable | $0 (the plan's monthly API credit is not claimed yet). Separately, a $100 promotional credit that expired on 13 Dec: about $72 was seen used, and the rest is assumed used | PC about 15 h to 13 Dec (6.6 h measured, about 8 h estimated; likely low); cloud 0 h; other 0 h |

**What the columns mean:**
- *Owner's time* is the time the owner spent working with Claude and at the computer on the project.
- *Plan usage* is the subscription's app, desktop and web use: the tier, and the share of it spent on this project.
- *Included API credit used* is the API credit that comes with the plan, spent on this project. Any promotional credit is noted separately.
- *Active compute* is only the time scripts and pipelines ran (assembly, binning, database builds, tests), on the PC, in the cloud or elsewhere. It does not include the owner's time or the time Claude spent working.

**How to keep it:** add one row per period. Fill in the plan usage share once the period is over and a realistic figure can be given. Give compute as hours split by where it ran, for example `PC 42 h, cloud 10 h, other 0 h`, from the run logs (on the PC: the runbook's `work\runbook\logs\` folder, the `total_h` column of `pilot_runner`'s `pilot_summary.tsv`, and the solver and assembly logs; for cloud machines, the provider's usage report). Don't count the same time span twice when the runbook starts the pilot. Rows are monthly for the first 6 months (to May 2027). After that they may become quarterly, and later yearly.

## What is measured and what is estimated

| Figure | How it is got | Measured or estimated |
|---|---|---|
| Owner's time | The owner's own estimate, checked against the timestamps of the owner's messages (grouped into sittings: a gap over 20 min starts a new one, plus 5 min per sitting) | Estimate |
| Subscription tier | Owner's account (the usage panel shows "Max" only) | Reported |
| Tokens per thread and model | The project usage report in the Claude app | Measured (excludes auto mode permission checks and turns in progress) |
| Weekly limit used | The plan usage panel, read before each Monday reset | Measured, but it covers all of the account's use, not only this project |
| Share of plan usage on this project | Weekly panel readings, judged against other use in the period | Estimate, made after the period ends |
| Dollar value of usage | Tokens priced at API list prices | Estimate |
| Included API credit used, and any promotional credit | API Console usage and balance | Measured; the December promotional credit is reported (about $72 seen used before it expired) |
| Active compute | Runbook and pilot logs (measured); development and test runs from their log timings (estimate) | Both, as marked |
| Cloud hours and cost | Provider's usage report and bill | Measured |

## Capturing it as it happens

The weekly project checks remind the owner each Monday, before the Monday 10 PM plan reset, to save a screenshot of the plan usage panel and the project usage report. Snapshots go in the project's shared folder (`research/contribution-snapshots/<date>/`), together with the owner's time for the week, the active compute hours from the run logs by machine, any API Console credit used, and any cloud bill. At the end of each period the row above is filled in from them.

December 2026 so far (13 Dec snapshot):
- **Active compute, about 15 h on the PC.** Measured: runbook preparation, 6.3 h (12 Dec 19:21 to 13 Dec 01:38 Pacific: QC database, PR2, rbcL build and calibration, host sketches, genome ANI catalogue), and pilot batch 0 from 13 Dec 14:44 Pacific, about 0.3 h by 15:04 and still running. Estimated: about 8 h of development and test runs from 11 to 13 Dec (solver packages 1 to 4, tier and size-limit tests): about 160 solver runs at roughly 2 to 3 min each with scoring, 16 assemblies, and builds. The scan did not cover `D:\Algae_Data`, the solver repo's builds, or a few test folders, so this is likely a few hours low. Add batch 0's hours at month end.
- **Owner's time, about 5 h:** 84 messages in the project chat in 24 sittings. Likely low, because it leaves out messages in threads and time at the PC.
