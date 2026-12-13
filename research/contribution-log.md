# Contribution log

What D. Slee put into the project each period, in Claude use and in compute, kept short for planning later projects. Scientific and software credit is in [CREDITS.md](../CREDITS.md).

| Period | Contributor | Subscription | Share of app, desktop and web usage on this project | Included API credit used on this project | Compute provided (hours, by where it ran) |
|---|---|---|---|---|---|
| Dec 2026 | D. Slee | Claude Max 5x | To be filled in after the month ends. To 13 Dec: 600.6M tokens over 31 threads (estimate: about $300 at API list prices, a rough figure from the project chat); whole-account weekly limit for the week to 14 Dec: 60% all models, 43% Fable | $0 (the plan's monthly API credit is not claimed yet). Separately, a $100 promotional credit that expired on 13 Dec: about $72 was seen used, and the rest is assumed used | PC about 23 h to 13 Dec (estimate, likely low); cloud 0 h; other 0 h |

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
| PC hours | Runbook and pilot logs (measured); file timestamps for development and test runs (estimate) | Both, as marked |
| Cloud hours and cost | Provider's usage report and bill | Measured |

## Capturing it as it happens

The weekly project checks remind the owner each Monday, before the Monday 10 PM plan reset, to save a screenshot of the plan usage panel and the project usage report. Snapshots go in the project's shared folder (`research/contribution-snapshots/<date>/`), together with the PC hours since the last snapshot, any API Console credit used, and any cloud bill. At the end of each period the row above is filled in from them.

December 2026 so far: 13 Dec snapshot. The PC figure is made of the runbook preparation (6.3 h, measured from 12 Dec 19:21 to 13 Dec 01:38 Pacific), the start of pilot batch 0 (13 Dec 14:44 Pacific; running at 15:04, about 0.3 h counted), and development and test runs from 11 to 13 Dec estimated from file timestamps. The timestamp scan did not cover `D:\Algae_Data`, the solver repo's builds, or a few test folders, so the PC total is likely a few hours low. Batch 0 was still running at 15:04 on 13 Dec; add its hours from `batch0.log` or `pilot_summary.tsv` at month end.
