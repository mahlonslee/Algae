# Novelty threshold calibration (PR2 5.1.1)

This folder holds the measured cut-offs that turn "percent identity to the closest reference" into a novelty call, and the evidence behind them. They are the package defaults (`taxonomy.py`), so nothing needs passing to use them.

| File | What it is |
|---|---|
| `thresholds.json` | The defaults: conservative objective, per lineage. Usable with `--thresholds` |
| `thresholds_balanced.json` | The alternative: balanced objective, per lineage. Finds more novelty and claims it wrongly about twice as often |
| `calibration_<marker>.json` | Every number in this report, for both objectives |
| `trials_<marker>.tsv.gz` | One row per leave-out test: query, lineage, what was hidden, truth, best identity, best hit |

Regenerate everything with:

```
python -m algae_markers build-ref --pr2 pr2_version_5.1.1_SSU_taxo_long.fasta.gz --out refs --threads 8
python -m algae_markers calibrate --refs refs --marker 18S --out calib --per-group 150 --threads 8
python -m algae_markers calibrate --refs refs --marker 16S_plastid --out calib --per-group 300 --threads 8
python scripts/calibration_report.py calib/calibration_18S.json calib/calibration_16S_plastid.json
```

The 18S run took just under 2 hours on 4 cores, nearly all of it BLAST; plastid 16S took 3 minutes. `--reuse-trials` refits from a saved `trials_<marker>.tsv` in seconds, for example to try `--objective balanced` or another `--keep`.

## Method

1. **Queries.** Named algal species (no `_sp.` or `_X` names) with a near-full-length sequence (18S 1,600 to 2,100 bp, plastid 16S 1,300 to 1,700 bp, under 1% ambiguous bases), one per species. Up to 150 (18S) or 300 (plastid 16S) species per lineage, taken round-robin across genera. The lineages are green algae, charophytes, red algae, glaucophytes, diatoms, other ochrophytes, haptophytes, cryptophytes, dinoflagellates, euglenids and chlorarachniophytes.
2. **Leave-out tests.** Each query is tested six times, each time hiding one more level from the references: the query record itself, then its whole species, genus, family, order and class.
3. **Search.** The pipeline's own BLAST settings: dc-megablast, one HSP per subject, e-value 1e-20, and at least 70% of the query covered. The best identity among the remaining hits is the score. One search with 1,000 hits per query covers most levels. Where a hidden taxon was so large that no hits were left (7 taxa, 361 tests), the query was searched again with that taxon removed through `-negative_seqidlist`.
4. **Truth.** The finest *named* rank the query still shares with any remaining reference. A placeholder name (`Chlorophyta_X`) doesn't count as shared, and tests where that makes the right answer ambiguous are left out of the exact-call score.
5. **Fitting.** Rank R's cut-off is fitted on tests whose closest remaining relative shares *exactly* R (positives) or no rank as fine as R (negatives). Tests with a closer relative are left out of that rank's fit, so the cut-off reflects same-rank pairs and not the mix of hiding levels.
   * **Conservative** (the default): the highest identity that still keeps 90% of those same-rank positives at or above it, with every lineage weighted equally.
   * **Balanced**: the identity that maximises balanced accuracy.

   A lineage gets its own set when it has at least 40 query species. A rank with fewer than 20 positives takes the all-lineage value (green-algal and charophyte families and orders are mostly unnamed in PR2) and is clipped between its fitted neighbours. Fitted ranks that come out in the wrong order, which happens when the marker can't tell them apart (plastid 16S in diatoms), are pooled to their mean rather than pushed down one by one.
6. **Scoring.** Genera are split into two halves by a hash of their name. Thresholds fitted on one half are scored on the other, and the results are pooled. All accuracies below are out-of-sample in this sense.

## What the numbers say

* **18S identity alone pins the exact novelty rank about a third of the time and comes within one step two-thirds of the time.** The family, order and class distributions overlap heavily (medians 98.1, 98.0 and 96.6%). Use the call as a candidate rank, read with the tree placement and the plastid marker.
* **18S: against the old rules of thumb on held-out genera**, the calibrated per-lineage cut-offs get the exact rank right more often (34% against 28%), are two or more steps too novel less often (4% against 6%), and make wrong new-genus claims equally often (10%). They miss slightly more new genera (43% against 40%), and their family and order cut-offs separate those ranks a little less well on their own (68% against 72% balanced accuracy), the price of the conservative objective. The lineages differ a lot: euglenid genus 81.2%, dinoflagellate 95.2%, diatom 96.1%, green-algal 98.3%, cryptophyte 98.6%.
* **Plastid 16S was the larger fix.** The old cut-offs called "new genus" for 38% of genomes that had a congener in the references, and were two or more steps too novel 18% of the time. The calibrated values bring those to 8% and 3%. In diatoms the marker barely separates ranks (everything from species to class sits at 97 to 99%), so it almost never claims novelty there, which is the honest answer for that marker. The price is real: on held-out genera the exact plastid call drops from 31% to 20%, and 55% of new genera are missed (called known or new species), against 18% before. Plastid 16S novelty calls should therefore be read as "rarely wrong when they claim novelty, often silent when there is some", and the 18S call should lead.
* **Known case:** *Ostreococcus tauri* with its genus hidden is 95.7% to the nearest Mamiellales and is called a new order candidate. The right call is new genus, since *Bathycoccus* is still present, and the tree places it next to *Bathycoccus*.
* **rbcL is not calibrated yet.** Its reference has to be built from NCBI, which is blocked on the cloud machine. On the PC, run `build-rbcl-ncbi`, then `calibrate --marker rbcL`.

## Nuclear 18S

1174 query species, 6245 leave-out tests. Query species per lineage: charophytes 150, chlorarachniophytes 10, cryptophytes 79, diatoms 150, dinoflagellates 150, euglenids 77, glaucophytes 6, green algae 150, haptophytes 102, other ochrophytes 150, red algae 150.

### Thresholds (percent identity to the closest reference)

| Set | species | genus | family | order | class |
|---|---|---|---|---|---|
| Rule of thumb (before) | 99.0 | 97.0 | 95.0 | 92.0 | 88.0 |
| **Calibrated, all lineages** | **98.6** | **95.2** | **84.8** | **82.8** | **76.0** |
| charophytes | 99.6 | 97.6 | 95.2 | 95.1 | 95.0 |
| cryptophytes | 99.3 | 98.6 | 97.8 | 96.8 | 92.2 |
| diatoms | 98.3 | 96.1 | 94.0 | 92.2 | 90.3 |
| dinoflagellates | 99.0 | 95.2 | 92.5 | 89.4 | 88.7 |
| euglenids | 95.5 | 81.2 | 77.7 | 76.6 | 70.0 |
| green algae | 99.0 | 98.3 | 96.4 | 96.3 | 87.2 |
| haptophytes | 99.5 | 98.2 | 95.7 | 95.6 | 94.8 |
| other ochrophytes | 98.9 | 97.0 | 93.5 | 93.4 | 92.6 |
| red algae | 98.6 | 97.0 | 92.3 | 90.4 | 86.5 |
| *balanced objective, all lineages* | *99.5* | *98.6* | *96.7* | *93.5* | *93.4* |

### Held-out accuracy (two-fold, split by genus)

Objective: **conservative** (keep 90% of true relatives above each cut-off).

| Measure | Rule of thumb | Calibrated, all lineages | Calibrated, per lineage | Per lineage, balanced objective |
|---|---|---|---|---|
| Exact novelty call | 28% | 25% | 34% | 43% |
| Call within one step | 65% | 54% | 66% | 75% |
| Call two or more steps too novel | 6% | 2% | 4% | 10% |
| Congener present, but called new genus or deeper | 10% | 6% | 10% | 21% |
| No congener left, but called known or new species | 40% | 56% | 43% | 25% |
| New-genus-or-deeper calls that are right | 94% | 95% | 94% | 90% |

Balanced accuracy of each rank cut-off on its own (held out):

| Rank | Rule of thumb | Calibrated, all lineages | Calibrated, per lineage | Per lineage, balanced objective |
|---|---|---|---|---|
| species | 81% | 80% | 80% | 81% |
| genus | 78% | 72% | 77% | 80% |
| family | 72% | 58% | 68% | 78% |
| order | 72% | 59% | 68% | 78% |
| class | 67% | 64% | 72% | 81% |

### Per lineage, held out, with per-lineage thresholds

Lineages without a row of their own in the threshold table use the all-lineage values.

| Lineage | Exact call | Within one step | False new genus | Missed new genus |
|---|---|---|---|---|
| charophytes | 45% | 73% | 9% | 47% |
| chlorarachniophytes | 24% | 76% | 26% | 9% |
| cryptophytes | 18% | 45% | 5% | 48% |
| diatoms | 18% | 47% | 8% | 65% |
| dinoflagellates | 35% | 61% | 7% | 55% |
| euglenids | 45% | 83% | 30% | 1% |
| glaucophytes | 6% | 44% | 0% | 22% |
| green algae | 33% | 72% | 5% | 46% |
| haptophytes | 43% | 81% | 7% | 24% |
| other ochrophytes | 34% | 67% | 9% | 40% |
| red algae | 46% | 78% | 11% | 37% |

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
| **Calibrated, all lineages** | **97.4** | **91.5** | **83.3** | **80.6** | **80.5** |
| diatoms | 98.0 | 97.9 | 97.8 | 97.7 | 96.1 |
| euglenids | 96.1 | 88.5 | 84.1 | 83.0 | 81.0 |
| green algae | 94.8 | 90.9 | 85.2 | 85.1 | 83.1 |
| red algae | 97.4 | 96.6 | 94.7 | 93.7 | 90.0 |
| *balanced objective, all lineages* | *99.2* | *96.6* | *94.5* | *94.1* | *92.7* |

### Held-out accuracy (two-fold, split by genus)

Objective: **conservative** (keep 90% of true relatives above each cut-off).

| Measure | Rule of thumb | Calibrated, all lineages | Calibrated, per lineage | Per lineage, balanced objective |
|---|---|---|---|---|
| Exact novelty call | 31% | 22% | 20% | 38% |
| Call within one step | 67% | 50% | 52% | 76% |
| Call two or more steps too novel | 18% | 4% | 3% | 6% |
| Congener present, but called new genus or deeper | 38% | 10% | 8% | 17% |
| No congener left, but called known or new species | 18% | 49% | 55% | 28% |
| New-genus-or-deeper calls that are right | 86% | 94% | 94% | 93% |

Balanced accuracy of each rank cut-off on its own (held out):

| Rank | Rule of thumb | Calibrated, all lineages | Calibrated, per lineage | Per lineage, balanced objective |
|---|---|---|---|---|
| species | 80% | 81% | 81% | 83% |
| genus | 79% | 68% | 68% | 81% |
| family | 73% | 55% | 56% | 74% |
| order | 74% | 58% | 58% | 75% |
| class | 65% | 53% | 52% | 79% |

### Per lineage, held out, with per-lineage thresholds

Lineages without a row of their own in the threshold table use the all-lineage values.

| Lineage | Exact call | Within one step | False new genus | Missed new genus |
|---|---|---|---|---|
| charophytes | 26% | 51% | 0% | 84% |
| chlorarachniophytes | 8% | 85% | 0% | 47% |
| cryptophytes | 23% | 38% | 0% | 87% |
| diatoms | 8% | 22% | 0% | 100% |
| dinoflagellates | 22% | 58% | 60% | 0% |
| euglenids | 30% | 74% | 15% | 14% |
| glaucophytes | 8% | 27% | 0% | 41% |
| green algae | 25% | 61% | 7% | 46% |
| haptophytes | 13% | 36% | 0% | 69% |
| other ochrophytes | 31% | 53% | 0% | 62% |
| red algae | 9% | 36% | 2% | 76% |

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

