# Contribution log

What D. Slee put into the project each period, in Claude use and in compute, kept short for planning later projects. Scientific and software credit is in [CREDITS.md](../CREDITS.md).

| Period | Contributor | Subscription | Share of app, desktop and web usage on this project | Included API credit used on this project | AI session time | Owner's interaction time | Compute time for scripts and pipelines (hours, by where it ran) |
|---|---|---|---|---|---|---|---|
| Dec 2026 | D. Slee | Claude Max 5x | To be filled in after the month ends. To 13 Dec: 600.6M tokens over 31 threads (estimate: about $300 at API list prices, a rough figure from the project chat); whole-account weekly limit for the week to 14 Dec: 60% all models, 43% Fable | $0 (the plan's monthly API credit is not claimed yet). Separately, a $100 promotional credit that expired on 13 Dec: about $72 was seen used, and the rest is assumed used | Cloud threads: about 46 h of wall-clock time with at least one thread open (31 threads); PC Claude session: about 16 h (estimate) | About 5 h in the project chat to 13 Dec (estimate, likely low) | PC about 15 h (6.6 h measured, about 8 h estimated); cloud 0 h; other 0 h |

**What each time column means:**
- *AI session time* is the time Claude sessions were working on the project: the cloud threads, and Claude working on the PC. Sessions often sit open while waiting, so wall-clock time overstates the work. The token count in the usage report is the firmer measure of AI work.
- *Owner's interaction time* is the time the owner spent reading and writing to Claude, and running things by hand.
- *Compute time* is only the time scripts and pipelines ran (assembly, binning, database builds, tests), wherever they ran, and is separate from AI and LLM work.

**How to keep it:** add one row per period. Fill in the usage share once the period is over and a realistic figure can be given. Give compute as hours split by where it ran, for example `PC 42 h, cloud 10 h, other 0 h`, counting wall-clock hours the machine was busy on project work, from the run logs (on the PC: the runbook's `work\runbook\logs\` folder and the `total_h` column of `pilot_runner`'s `pilot_summary.tsv`; for cloud machines, the provider's usage report). Don't add the runbook and pilot figures for the same time span together. Rows are monthly for the first 6 months (to May 2027). After that they may become quarterly, and later yearly.

## What is measured and what is estimated

| Figure | How it is got | Measured or estimated |
|---|---|---|
| Subscription tier | Owner's account (the usage panel shows "Max" only) | Reported |
| Tokens per thread and model | The project usage report in the Claude app | Measured (excludes auto mode permission checks and turns in progress) |
| Weekly limit used | The plan usage panel, read before each Monday reset | Measured, but it covers all of the account's use, not only this project |
| Share of app, desktop and web usage on this project | Weekly panel readings, judged against other use in the period | Estimate, made after the period ends |
| Dollar value of usage | Tokens priced at API list prices | Estimate |
| Included API credit used, and any promotional credit | API Console usage and balance | Measured; the December promotional credit is reported (about $72 seen used before it expired) |
| AI session time, cloud | Each thread's start and last activity in the project | Measured span, but it counts idle waiting, so it is an upper bound |
| AI session time, PC | File activity on the PC outside the runbook and pilot runs | Estimate |
| Owner's interaction time | Timestamps of the owner's messages, grouped into sittings (a gap over 20 min starts a new one, plus 5 min per sitting) | Estimate. It is likely low because it covers the project chat only, not messages in threads or time at the PC |
| Compute time | Runbook and pilot logs (measured); development and test runs from their log timings and file timestamps (estimate) | Both, as marked |
| Cloud hours and cost | Provider's usage report and bill | Measured |

## Capturing it as it happens

The weekly project checks remind the owner each Monday, before the Monday 10 PM plan reset, to save a screenshot of the plan usage panel and the project usage report. Snapshots go in the project's shared folder (`research/contribution-snapshots/<date>/`), together with any API Console credit used and any cloud bill. Each snapshot also records the week's hours, split three ways: AI session time (the thread list's start and last-activity times, plus Claude's working time on the PC), the owner's interaction time (the owner's own estimate, checked against message timestamps), and compute time (script and pipeline run times from the logs, by machine). At the end of each period the row above is filled in from them.

December 2026 so far: 13 Dec snapshot.
- **Compute, about 15 h on the PC.** Measured: runbook preparation, 6.3 h (12 Dec 19:21 to 13 Dec 01:38 Pacific: QC database, PR2, rbcL build and calibration, host sketches, genome ANI catalogue), and pilot batch 0 from 13 Dec 14:44 Pacific, about 0.3 h by 15:04 and still running. Estimated: about 8 h of development and test runs from 11 to 13 Dec (solver packages 1 to 4, tier and size-limit tests): about 160 solver runs at roughly 2 to 3 min each with scoring, 16 assemblies, and builds.
- **AI session time.** Cloud threads were open across about 46 h of wall-clock time (12 Dec 01:35 UTC to 13 Dec 23:20 UTC). Claude working on the PC accounts for about 16 h of file activity outside the runbook and pilot runs, partly overlapping the test runs it started.
- **Owner's interaction time:** about 5 h, from 84 messages in the project chat in 24 sittings.

The PC timestamp scan did not cover `D:\Algae_Data`, the solver repo's builds, or a few test folders, so the PC figures are likely a few hours low. Add batch 0's hours from `batch0.log` or `pilot_summary.tsv` at month end.
