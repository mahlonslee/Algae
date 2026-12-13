# Contribution log

What D. Slee put into the project each period, kept short for planning later projects. Scientific and software credit is in [CREDITS.md](../CREDITS.md).

Reports are kept per period in [research/contribution-log/](contribution-log/), nested **week → month → quarter → year**. Each tier is added up from the closed periods beneath it. An open period has an *interim* report (to date); a closed one has a *final* report that is not edited afterwards, except for a dated correction note.

| Period | Status | Contributor | Owner's time | Plan usage (app, desktop and web) | Included API credit used | Active compute (hours, by where it ran) |
|---|---|---|---|---|---|---|
| [Dec 2026](contribution-log/monthly/2026-12.md) | Interim, as of 13 Dec | D. Slee | About 5 h to 13 Dec (estimate, likely low) | Claude Max 5x. Share on this project: to be filled in after the month ends. To 13 Dec: 600.6M tokens over 31 threads (about $300 at API list prices, a rough estimate); whole-account weekly limit for the week to 14 Dec: 60% all models, 43% Fable | $0 (the plan's monthly API credit is not claimed yet). Separately, a $100 promotional credit that expired on 13 Dec: about $72 was seen used, and the rest is assumed used | PC about 15 h to 13 Dec (6.6 h measured, about 8 h estimated; likely low); cloud 0 h; other 0 h |

Open reports: [week to 14 Dec 2026](contribution-log/weekly/2026-12-14.md), [December 2026](contribution-log/monthly/2026-12.md), [Q4 2026](contribution-log/quarterly/2026-Q4.md), [2026](contribution-log/yearly/2026.md). All are interim; none has closed yet.

**What the columns mean:**
- *Owner's time* is the time the owner spent working with Claude and at the computer on the project.
- *Plan usage* is the subscription's app, desktop and web use: the tier, and the share of it spent on this project.
- *Included API credit used* is the API credit that comes with the plan, spent on this project. Any promotional credit is noted separately.
- *Active compute* is only the time scripts and pipelines ran (assembly, binning, database builds, tests), on the PC, in the cloud or elsewhere. It does not include the owner's time or the time Claude spent working.

## Reporting periods

| Tier | Closes | Built from | Adds at close | File |
|---|---|---|---|---|
| Week | Monday 10 PM Pacific, at the plan's weekly reset | The weekly capture (below) | — | `weekly/<closing date>.md` |
| Month | Calendar month end (the plan's renewal day is not recorded) | Its closed weeks; a week that spans two months is split by day | The owner's share of plan usage for this project, and API Console spend | `monthly/<YYYY-MM>.md` |
| Quarter | End of March, June, September, December | Its 3 closed months | A short note on changes in priorities or limits | `quarterly/<YYYY>-Q<n>.md` |
| Year | 31 December | Its 4 closed quarters | A short summary | `yearly/<YYYY>.md` |

A period's report is *interim* (labelled "interim, as of <date>", with figures still to be judged shown as pending) until the period ends and its figures are realistic: shares judged, bills in, late runs added. It is then written as *final* ("final, closed <date>"). A tier can only be final once everything beneath it is closed. Interim reports are regenerated at each weekly capture or on request.

The table above shows the finished tier that fits the project's age: monthly rows for the first 6 months (to May 2027), then quarterly, then yearly, with the current open period as an interim row. Compute comes from the run logs (on the PC: the runbook's `work\runbook\logs\` folder, the `total_h` column of `pilot_runner`'s `pilot_summary.tsv`, and the solver and assembly logs; for cloud machines, the provider's usage report). Don't count the same time span twice when the runbook starts the pilot.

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

The weekly project checks remind the owner each Monday, before the Monday 10 PM plan reset, to save a screenshot of the plan usage panel and the project usage report. Snapshots go in the project's shared folder (`research/contribution-snapshots/<date>/`), together with the owner's time for the week, the active compute hours from the run logs by machine, any API Console credit used, and any cloud bill. These are the raw capture for the weekly report.

The weekly report is written from that snapshot and is interim until the reset. At each close, the tier above is regenerated from the closed periods beneath it. The December details, and how each figure was worked out, are in the [week to 14 Dec report](contribution-log/weekly/2026-12-14.md).
