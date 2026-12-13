# Novelty threshold calibration (PR2 5.1.0)

This folder holds the measured cut-offs that turn "percent identity to the closest reference" into a novelty call, and the evidence behind them. They are the package defaults (`taxonomy.py`), so nothing needs passing to use them.

| File | What it is |
|---|---|
| `thresholds.json` | The defaults: conservative objective, per lineage. Usable with `--thresholds` |
| `thresholds_balanced.json` | The alternative: balanced objective, per lineage. Finds more novelty and claims it wrongly about twice as often |
| `calibration_<marker>.json` | Every number in this report, for both objectives |
| `trials_<marker>.tsv.gz` | One row per leave-out test: query, lineage, what was hidden, truth, best identity, best hit |

Regenerate everything with:

```
python -m algae_markers build-ref --pr2 pr2_version_5.1.0_SSU_taxo_long.fasta.gz --out refs --threads 8
python -m algae_markers calibrate --refs refs --marker 18S --out calib --per-group 150 --threads 8
python -m algae_markers calibrate --refs refs --marker 16S_plastid --out calib --per-group 300 --threads 8
python scripts/calibration_report.py calib/calibration_18S.json calib/calibration_16S_plastid.json
```

The 18S run took just under 2 hours on 4 cores, nearly all of it BLAST; plastid 16S took 3 minutes. `--reuse-trials` refits from a saved `trials_<marker>.tsv` in seconds, for example to try `--objective balanced` or another `--keep`.

## Method

1. **Queries.** Named algal species (no `_sp.` or `_X` names) with a near-full-length sequence (18S 1,600 to 2,100 bp, plastid 16S 1,300 to 1,700 bp, under 1% ambiguous bases), one per species. Up to 150 (18S) or 300 (plastid 16S) species per lineage, taken round-robin across genera so large genera don't dominate. The lineages are green algae, charophytes, red algae, glaucophytes, diatoms, other ochrophytes, haptophytes, cryptophytes, dinoflagellates, euglenids and chlorarachniophytes.
2. **Leave-out tests.** Each query is tested six times. Each time one more level is hidden from the references: the query record itself, then its whole species, genus, family, order and class. Each level imitates a new genome whose closest reference relative is a conspecific, a congener, and so on.
3. **Search.** The search uses the pipeline's own BLAST settings: dc-megablast, one HSP per subject, e-value 1e-20, and at least 70% of the query covered. The best identity among the hits that remain is the score. One search with 1,000 hits per query covers most levels. Where a hidden taxon was so large that no hits were left (7 taxa, 361 tests), the query was searched again with that taxon removed through `-negative_seqidlist`.
4. **Truth.** The truth is the finest *named* rank the query still shares with any remaining reference. A rank named only by a placeholder (`Chlorophyta_X`) doesn't count as shared, and tests where that makes the right answer ambiguous are left out of the exact-call score.
5. **Fitting.** Each rank is a yes or no question: is a relative at this rank still in the references?
   * **Conservative** (the default): the cut-off is the highest identity that still keeps 90% of true same-rank pairs at or above it, with every lineage weighted equally. A "new genus" call is then wrong about 10% of the time when a congener exists.
   * **Balanced**: the cut-off maximises balanced accuracy, so false and missed novelty count the same.

   The cut-offs are forced to decrease from species to class. A lineage gets its own set when it has at least 40 query species. A rank with fewer than 20 tests takes the all-lineage value; charophyte orders, for example, are all unnamed in PR2.
6. **Scoring.** Genera are split into two halves by a hash of their name. Thresholds fitted on one half are scored on the other, and the results are pooled. All the accuracies below are out-of-sample in this sense.

## What the numbers say

* **18S identity alone pins the exact novelty rank about a third of the time and comes within one step two-thirds of the time.** The family, order and class distributions overlap heavily, with medians of 98.1, 98.0 and 96.6%. Sister families in big orders are often as close as congeners. Use the call as a candidate rank, and read it next to the tree placement and the plastid marker.
* **The old 18S rules of thumb were not far off on average**, at about 10% false new-genus claims. The real change is per lineage. Euglenids need far lower cut-offs (genus 83.1%). Green algae, cryptophytes and haptophytes need higher ones (genus 98.3 to 98.7%). Diatoms, dinoflagellates and red algae sit in between. Per-lineage values raise the exact-call rate from 28% to 34% and cut missed new genera from 40% to 37%, with false new-genus claims about level at 12% against 10%.
* **Plastid 16S was the larger fix.** The old cut-offs called "new genus" for 38% of genomes that had a congener in the references, and called two or more steps too novel 18% of the time. The calibrated per-lineage values bring those down to 11% and 3%. Plastid 16S barely separates ranks in diatoms, where everything from species to class sits at 97 to 99%. There the calibrated cut-offs almost never claim novelty, which is the honest answer for that marker.
* **Known cost: about 8% of 18S calls are two or more steps too novel.** The bundled test case is one of them. *Ostreococcus tauri* with its genus hidden is 95.7% to the nearest Mamiellales, below 90% of green-algal same-family pairs, so it is called a new order candidate. The right call is new genus, since *Bathycoccus* is still present. The tree places it next to *Bathycoccus*.
* **rbcL is not calibrated yet.** Its reference has to be built from NCBI, which is blocked on the cloud machine. On the PC, run `build-rbcl-ncbi` and then `calibrate --marker rbcL`, and copy the result into `taxonomy.py` or pass it with `--thresholds`.

## Nuclear 18S

1174 query species, 6245 leave-out tests. Query species per lineage: charophytes 150, chlorarachniophytes 10, cryptophytes 79, diatoms 150, dinoflagellates 150, euglenids 77, glaucophytes 6, green algae 150, haptophytes 102, other ochrophytes 150, red algae 150.

### Thresholds (percent identity to the closest reference)

| Set | species | genus | family | order | class |
|---|---|---|---|---|---|
| Rule of thumb (before) | 99.0 | 97.0 | 95.0 | 92.0 | 88.0 |
| **Calibrated, all lineages** | **98.6** | **96.2** | **92.3** | **90.4** | **86.8** |
| charophytes | 99.6 | 97.7 | 92.3 | 90.4 | 90.3 |
| cryptophytes | 99.3 | 98.7 | 98.1 | 98.0 | 93.0 |
| diatoms | 98.3 | 96.6 | 94.5 | 94.0 | 92.5 |
| dinoflagellates | 99.0 | 96.8 | 93.4 | 92.6 | 91.2 |
| euglenids | 95.5 | 83.1 | 79.5 | 77.9 | 70.0 |
| green algae | 99.0 | 98.5 | 96.8 | 96.7 | 94.8 |
| haptophytes | 99.5 | 98.3 | 97.7 | 96.3 | 95.7 |
| other ochrophytes | 98.9 | 97.4 | 94.1 | 94.0 | 93.9 |
| red algae | 98.6 | 97.2 | 93.1 | 92.3 | 89.7 |
| *balanced objective, all lineages* | *99.5* | *98.6* | *97.4* | *96.8* | *94.4* |

### Held-out accuracy (two-fold, split by genus)

Objective: **conservative** (keep 90% of true relatives above each cut-off).

| Measure | Rule of thumb | Calibrated, all lineages | Calibrated, per lineage | Per lineage, balanced objective |
|---|---|---|---|---|
| Exact novelty call | 28% | 26% | 34% | 42% |
| Call within one step | 65% | 59% | 66% | 74% |
| Call two or more steps too novel | 6% | 5% | 8% | 12% |
| Congener present, but called new genus or deeper | 10% | 8% | 12% | 23% |
| No congener left, but called known or new species | 40% | 49% | 37% | 23% |
| New-genus-or-deeper calls that are right | 94% | 94% | 93% | 90% |

Balanced accuracy of each rank cut-off on its own (held out):

| Rank | Rule of thumb | Calibrated, all lineages | Calibrated, per lineage | Per lineage, balanced objective |
|---|---|---|---|---|
| species | 81% | 80% | 80% | 81% |
| genus | 78% | 75% | 79% | 79% |
| family | 72% | 69% | 72% | 79% |
| order | 72% | 70% | 76% | 75% |
| class | 67% | 66% | 73% | 83% |

### Per lineage, held out, with per-lineage thresholds

Lineages without a row of their own in the threshold table use the all-lineage values.

| Lineage | Exact call | Within one step | False new genus | Missed new genus |
|---|---|---|---|---|
| charophytes | 36% | 65% | 10% | 41% |
| chlorarachniophytes | 51% | 88% | 26% | 6% |
| cryptophytes | 20% | 60% | 5% | 47% |
| diatoms | 21% | 51% | 10% | 57% |
| dinoflagellates | 38% | 63% | 10% | 40% |
| euglenids | 33% | 57% | 34% | 1% |
| glaucophytes | 31% | 100% | 0% | 0% |
| green algae | 32% | 68% | 8% | 40% |
| haptophytes | 48% | 87% | 9% | 19% |
| other ochrophytes | 37% | 68% | 12% | 35% |
| red algae | 40% | 73% | 15% | 36% |

### Identity to the closest remaining reference, by what it shares with the query

| Closest remaining reference shares | Tests | 5th percentile | Median | 95th percentile |
|---|---|---|---|---|
| species | 569 | 97.8 | 99.9 | 100.0 |
| genus | 1174 | 94.4 | 99.5 | 100.0 |
| family | 784 | 82.1 | 98.1 | 99.9 |
| order | 1088 | 81.9 | 98.0 | 99.9 |
| class | 1311 | 85.0 | 96.6 | 99.9 |
| subdivision | 315 | 85.8 | 93.5 | 98.9 |
| division | 442 | 85.9 | 93.5 | 98.7 |
| supergroup | 90 | 85.2 | 93.4 | 95.7 |

## Plastid 16S

487 query species, 2696 leave-out tests. Query species per lineage: charophytes 18, chlorarachniophytes 4, cryptophytes 8, diatoms 74, dinoflagellates 6, euglenids 117, glaucophytes 5, green algae 154, haptophytes 13, other ochrophytes 15, red algae 73.

### Thresholds (percent identity to the closest reference)

| Set | species | genus | family | order | class |
|---|---|---|---|---|---|
| Rule of thumb (before) | 99.5 | 98.0 | 96.0 | 93.0 | 90.0 |
| **Calibrated, all lineages** | **97.4** | **92.0** | **87.6** | **86.0** | **84.9** |
| diatoms | 97.4 | 97.3 | 97.2 | 97.1 | 97.0 |
| euglenids | 96.1 | 89.7 | 85.7 | 84.1 | 82.6 |
| green algae | 94.8 | 90.9 | 85.9 | 85.8 | 84.5 |
| red algae | 97.4 | 96.6 | 94.9 | 94.3 | 93.0 |
| *balanced objective, all lineages* | *99.2* | *96.5* | *94.5* | *94.2* | *93.6* |

### Held-out accuracy (two-fold, split by genus)

Objective: **conservative** (keep 90% of true relatives above each cut-off).

| Measure | Rule of thumb | Calibrated, all lineages | Calibrated, per lineage | Per lineage, balanced objective |
|---|---|---|---|---|
| Exact novelty call | 31% | 26% | 22% | 39% |
| Call within one step | 67% | 59% | 57% | 75% |
| Call two or more steps too novel | 18% | 8% | 3% | 8% |
| Congener present, but called new genus or deeper | 38% | 20% | 11% | 17% |
| No congener left, but called known or new species | 18% | 35% | 42% | 27% |
| New-genus-or-deeper calls that are right | 86% | 91% | 94% | 93% |

Balanced accuracy of each rank cut-off on its own (held out):

| Rank | Rule of thumb | Calibrated, all lineages | Calibrated, per lineage | Per lineage, balanced objective |
|---|---|---|---|---|
| species | 80% | 81% | 81% | 83% |
| genus | 79% | 75% | 75% | 81% |
| family | 73% | 61% | 59% | 75% |
| order | 74% | 66% | 65% | 75% |
| class | 65% | 60% | 58% | 80% |

### Per lineage, held out, with per-lineage thresholds

Lineages without a row of their own in the threshold table use the all-lineage values.

| Lineage | Exact call | Within one step | False new genus | Missed new genus |
|---|---|---|---|---|
| charophytes | 26% | 51% | 0% | 35% |
| chlorarachniophytes | 69% | 100% | 0% | 33% |
| cryptophytes | 21% | 38% | 7% | 63% |
| diatoms | 8% | 22% | 3% | 97% |
| dinoflagellates | 22% | 53% | 60% | 0% |
| euglenids | 34% | 85% | 18% | 7% |
| glaucophytes | 8% | 69% | 0% | 27% |
| green algae | 22% | 56% | 10% | 41% |
| haptophytes | 16% | 46% | 13% | 65% |
| other ochrophytes | 42% | 58% | 0% | 33% |
| red algae | 14% | 51% | 4% | 38% |

### Identity to the closest remaining reference, by what it shares with the query

| Closest remaining reference shares | Tests | 5th percentile | Median | 95th percentile |
|---|---|---|---|---|
| species | 222 | 94.8 | 99.9 | 100.0 |
| genus | 464 | 88.2 | 98.3 | 100.0 |
| family | 338 | 84.2 | 95.3 | 99.5 |
| order | 491 | 82.6 | 94.4 | 99.5 |
| class | 589 | 81.8 | 92.8 | 99.2 |
| subdivision | 93 | 88.6 | 97.7 | 98.9 |
| division | 342 | 82.2 | 89.5 | 93.4 |
| supergroup | 10 | 90.3 | 90.5 | 91.4 |
| domain | 125 | 80.1 | 83.5 | 90.4 |

