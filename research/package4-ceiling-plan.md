# Package 4: the evidence-gated 150 Mb ceiling

Written 2026-12-12. Companion to [solver-changes-plan.md](solver-changes-plan.md) (package 4 section and Revisions 4 to 6) and to the package 3 review in [review/wp3_rev6.review.md](review/wp3_rev6.review.md). Written plan only: no code has been changed. Everything below runs on the 64 GB Windows PC on native Windows, with no Ubuntu and no new downloads except where marked **Ask Dan**.

Code references are to the package 3 diff (`algae/wp3-merge` against `windows-port` at `d56dd18`) and to Xu's commit `e03c9bf`. Search for the quoted text, not the line number.

## Summary for Dan

The 150 Mb limit is already on in the `--algae` profile, but as a blunt parameter change (Revision 4, amendment 5): any bin the solver treats as a eukaryote may now grow to 150 Mb, including bins with almost no marker evidence. That was a safe shortcut for the culture-like test samples. It is not safe for the 109 environmental pilot samples, where marker-poor DNA from many organisms at similar depth can snowball into one large "soup" bin that looks like a big new alga.

Package 4 makes the 150 Mb limit conditional. A bin may grow past 45 Mb only when the eukaryote markers from package 3 show it is one eukaryote: at least 20 of them present and at most 10% duplicated beyond what its ploidy explains. Every other bin goes back to 45 Mb (eukaryote-like) or 16 Mb (bacterial), as in Xu's code.

| | Today with `--algae` | After package 4 |
|---|---|---|
| Bin with good eukaryote evidence | 150 Mb | 150 or 200 Mb (both tested) |
| Eukaryote-like bin without that evidence | 150 Mb | 45 Mb |
| Bacterial bin | 16 Mb | 16 Mb |
| Size trigger for splitting a suspected soup | fixed 35 Mb | 78% of the bin's own ceiling |

Why it matters for the pilot: 32 of the 109 shortlisted runs have a dominant alga whose assumed genome is above 45 Mb (*Coccomyxa* 49, *Aureococcus* 57, *Monoraphidium* 70, *Guillardia* 87, two unnamed at 100, *Chlamydomonas* 115, *Emiliania* 141, two *Symbiodinium* at about 1,100). Everything up to *Chlamydomonas* fits under 150 Mb. *Emiliania huxleyi*'s reference assembly is about 168 Mb ([Read et al. 2013](https://www.doi.org/10.1038/NATURE12221)), so its six runs sit right at or over the limit; so every ceiling test runs at both 150 and 200 Mb (Dan's decision) and the exit test picks one. *Symbiodinium* is out of reach at any setting on this PC.

Effort: 1 to 2 days of building and about 2 days of test runs, mostly unattended. It is a small change in the solver core, in both Python and Rust, built on top of package 3.

## Before starting

Package 4 starts only when all of these hold:

1. Package 3 review items A to D are closed and `algae/wp3-merge` is merged into `windows-port`, with `--algae` turning `euk_markers` on.
2. Review item B in particular is done (the `euk_vec` Python loop replaced and the vector cached in `_set_stats`). Package 4 evaluates the same eukaryote vectors in the same places, so without B its cost doubles on the largest bins, which are exactly the ones this package lets grow.
3. The package 3 results table, rerun after A to D, is the baseline for every "unchanged" check below. Record its commit in `results/solver_changes_log.tsv`.

## What the code does now

- **Ceiling choice.** In the four merge evaluators (Python `_pair_terms` and the two `bucket_solver.py` merge evaluations; Rust `solver.rs` merge terms and `bucket.rs` `bucket_pair_terms_par`) the ceiling is `max_genome_bp_euk` when the union is in the sparse class or eukaryote-positive (`is_euk_sparse || pos`), else `max_genome_bp`. Exceeding it adds 1,000 nats, a hard veto.
- **`--algae`** sets `max_genome_bp_euk = 150e6`. Nothing else knows about the larger value.
- **`split_soup_round`** still uses the literal `35.0e6` as its size trigger, so every eukaryote bin over 35 Mb is a split candidate, including the 101 Mb *Chlamydomonas* bin in T4, which survived only because the split was refused for another reason. That reason is not yet logged.
- **`bucket_solver.py` line 1675** (sub-core moves) uses `max_genome_bp_euk` directly.
- **Eukaryote evidence is already computed** where it is needed: `euk_merge_terms` (Python) and `EukMatrix::terms` (Rust) build the union's marker vector `XAB`, the ploidy allowance `allow`, and the presence count, for every candidate merge that could be eukaryote-positive. The gate below reuses these numbers, so it adds almost no work.

## Design

1. **Three parameters**, appended to the end of `Params` and `SolverParamsC` on both sides, ABI version 8 to 9:
   - `max_genome_bp_euk_pos` (float, default equal to `max_genome_bp_euk`, so nothing changes until it is raised)
   - `euk_ceiling_min_present` (int, default 20)
   - `euk_ceiling_max_dup` (float, default 0.10)
2. **The gate ("eukaryote-confirmed").** For a union (or a single bin, with B empty), it is confirmed when all hold:
   - it is eukaryote-positive as in package 3 (`present >= euk_min_present`, `nbac < 38`, `nar < 15`);
   - `present >= euk_ceiling_min_present`, counting eukaryote markers above 0.3 in `XAB`;
   - `scg_dup_sum(XAB, allow) / present <= euk_ceiling_max_dup`, with `allow = max(ploidy(A), ploidy(B)) + scg_slack`, exactly the allowance package 3 already uses.
   This is the union's total duplication, not the new duplication the merge would add. That matters: a bin that has already absorbed a second eukaryote keeps failing the gate and stays capped at 45 Mb.
3. **Ceiling in force** = `max_genome_bp_euk_pos` if confirmed; else `max_genome_bp_euk` if sparse or eukaryote-positive; else `max_genome_bp`.
   `euk_merge_terms` and `EukMatrix::terms` return a third value, `confirmed`, next to `pos` and `cs_euk`. The early-exit shortcut stays valid, because a pair too poor to be eukaryote-positive cannot be confirmed.
4. **One helper for the per-bin ceiling**, `ceiling_for(bin)` in Python and Rust, used by `split_soup_round` and by `bucket_solver.py` line 1675 (the receiving bin's ceiling), and by any other size check the inventory in step 1 finds.
5. **`split_soup_round` size trigger** = `0.78 * ceiling_for(bin)` in place of `35.0e6`. Unchanged for bins capped at 45 Mb (0.78 × 45 = 35.1, so 35.0 is kept literally for that case to stay byte-identical); about 117 Mb for confirmed bins, so a whole confirmed alga is no longer a size candidate. The `may_hold_two_eukaryotes` flag from package 3 stays report-only.
6. **`--algae`** changes from `max_genome_bp_euk = 150e6` to `max_genome_bp_euk = 45e6, max_genome_bp_euk_pos = 150e6`.
7. **Manifest columns** per bin: `ceiling_mb`, `euk_present`, `euk_dup_frac`, `euk_confirmed`. These make every large bin explainable after the run, and they are what Dan reads when a pilot bin is over 45 Mb.
8. **Left alone:** `fork_max_bp` (12 Mb, a prokaryote strain feature), the fine sweep (`_scg_cost`, `scg_cost_fast_sub`), and the package 2 rejoin pass unless step 1 shows it has its own size limit, in which case it calls `ceiling_for` too.

Why the thresholds: the in-loop eukaryote list has about 63 to 68 profiles after the bacteria-blind filter (68) and the drop of the five weak profiles. 20 present is about a third of it. *Chlamydomonas*, the worst case for detection (88% in package 1b), should reach well over 50 (an estimate; P1 records the real count); a 2x plant host rarely reaches 20 because its genes are fragmented. Two whole algae in one bin put their duplication fraction near 0.5 (T3a's deliberately merged bin: 31.6 over 59 present), far above 0.10; a single alga sits near zero.

## Steps

1. **Inventory.** In the port, search Python and Rust for `max_genome_bp`, `max_genome_bp_euk`, `35.0e6`, `16e6`, `45e6`, `4.5e7` and `genome_bp`. List every size check in the solver, the rejoin pass, `replicon_filter.py` and `run.py`. Also log, on T4 with today's code, whether `split_soup_round` tried the 101 Mb bin and why it refused. If any size check outside the ones named above exists, add it to point 4 before coding; if the T4 refusal was luck rather than a rule, report it.
2. **Gate and helper, Python.** Implement points 1 to 4 and 7. Unit tests next to `test_euk_merge_terms`:
   - a haploid alga with 50 markers at 1.0 plus a marker-free piece: confirmed;
   - the same alga plus a second alga sharing 40 markers: not confirmed (fraction near 0.4);
   - a diploid with copy-2 stems on 50 markers: confirmed (ploidy base 2);
   - a bin with 15 markers: not confirmed, ceiling 45 Mb;
   - a bin with `nbac = 40`: not confirmed, ceiling 16 Mb;
   - with `max_genome_bp_euk_pos` at its default, every ceiling equals today's.
3. **Rust.** Same in `solver.rs` and `bucket.rs`; append the three fields at the end of `SolverParamsC` and the Rust struct; bump `ABI_VERSION` to 9. Extend `test_euk_markers_parity` so that its synthetic tier contains a pair that is eukaryote-positive but not confirmed and one that is confirmed, through both `pair_terms_par` and `bucket_pair_terms_par`.
4. **Switch-off checks** (step S below), then the sweep and tiers (steps P1 to P5), in that order. One change per log row.
5. **Review.** Send the diff plus the results table to an independent review session before merging into `windows-port`, as for package 3. The diff is small, so an Opus review is enough unless the parity test needed changes beyond the new pair types.

## Tests

All runs are single jobs on the PC with `--max-ram-gb 46`, other applications closed. Every number goes into `results/solver_changes_log.tsv`. "Unchanged" means within 0.5 points of completeness and purity of the package 3 baseline (after A to D).

### S. Nothing changes by accident

| # | Run | Pass when |
|---|---|---|
| S1 | T6 and T6s, switch off (no `--algae`) | Byte-identical to the package 3 baseline |
| S2 | T1, T2, T3a, T3b, T3s, T5, with `--algae` but `max_genome_bp_euk_pos = 45e6` | Byte-identical to package 3 with `--algae` and `max_genome_bp_euk = 45e6` |
| S3 | Python against Rust on T1, T3a, T4 | Identical bins |
| S4 | Unit tests | The 94 that pass today still pass, plus the new ones; the 14 that need Xu's data still the only failures |

### P. The ceiling does its job

| # | Run | Pass when |
|---|---|---|
| P1 | T4 (*Chlamydomonas* 25x plus three bacteria) at `max_genome_bp_euk_pos` 45, 80, 150 and 200 Mb | At 150 and at 200: one bin holds at least 85% of the reference at purity at least 97% (today 98.31 / 100), and that bin's manifest shows `euk_confirmed = true`. At 45 and 80: recorded only, expected to fragment. Solver wall time at 150 and 200 no more than 10% above the package 3 run |
| P2 | T5 (T1 plus *Arabidopsis* at 2x) at 45, 80, 150 and 200 Mb | At every setting: no bin over 45 Mb holds more than 5% plant sequence; the *O. tauri* bin unchanged |
| P3 | **New T5e, equal-depth host**: T1 reads plus *Arabidopsis* at 30x (about 4 Gbp extra; reference already on the PC) | No bin holds more than 5% of both references; the *O. tauri* bin unchanged. A large *Arabidopsis* bin is allowed (it is a real eukaryote, and the host veto removes it later) but must be recorded with its `euk_dup_frac` |
| P4 | **New T9, marker-poor soup**: 3x each of six eukaryote genomes already on the PC (*O. tauri*, *O. lucimarinus*, *Chlamydomonas*, *N. oceanica*, *P. tricornutum*, *Arabidopsis* chromosome 1) plus the T6 bacteria, about 1.5 Gbp in all | With package 4 at both 150 and 200 Mb: no bin over 45 Mb. With today's blunt 150 Mb setting: record the largest bin and how many references it mixes. This is the test that shows the gate is worth having; if today's setting also produces no bin over 45 Mb, record it and keep the gate anyway, since it costs nothing |
| P5 | T1, T2, T3a, T3b, T3s at 150 and at 200 Mb | Unchanged against the package 3 baseline. No bin over 45 Mb anywhere |

### M. It fits the PC

| # | Run | Pass when |
|---|---|---|
| M1 | **New T4d, depth stress**: *Chlamydomonas* at 60x plus the three bacteria, about 7 Gbp, close to the 10 Gbp cap, at 150 and 200 Mb | Whole-pipeline peak memory under 46 GB; one *Chlamydomonas* bin as in P1. Record wall time per stage. If memory passes 46 GB, stop and report: the remedy is a lower read cap for large-genome samples, not a solver change |
| M2 | T4 at 150 and 200 Mb | Peak memory no more than 1 GB above the package 3 run (12 GB pipeline, 1.02 GB solver) |

### H. Hold-out, once

| # | Run | Pass when |
|---|---|---|
| H1 | T7 (diploid diatom) with every switch on | Within 0.5 points of the package 3 T7 row (after review item D supplies the comparison). The diatom is about 27 Mb, so this checks that nothing else moved, not the ceiling |

### Exit test

S1 to S4, P1, P2, P3, P5, M1, M2 and H1 pass, and P4 shows no bin over 45 Mb with package 4 on. Then merge into `windows-port` and change `--algae` as in design point 6.

**Choosing 150 or 200 Mb (Dan, 2026-12-12: test both).** P1, P2, P4, P5, M1 and M2 run at both values. Set `max_genome_bp_euk_pos` in `--algae` to 200 Mb if every one of them passes at 200; otherwise 150 Mb, and report which test failed at 200. Record both rows in the log either way. H1 is run once, at the chosen value.

## Open questions for Dan

1. **Emiliania (decided 2026-12-12).** Six shortlist runs are *Emiliania*, whose reference is about 168 Mb, not the 141 Mb in the shortlist's size table, so 150 Mb would cut it into pieces. Dan chose to test both 150 and 200 Mb; the rule for picking one is under "Exit test". The gate, not the number, is what holds soup back.
2. **Downloads.** None of the tests above needs a new download; *Arabidopsis*, the five algae and the T6 bacteria are already on the PC. A real *Emiliania* test (reference about 168 Mb, reads simulated) would need the reference. **Ask Dan** before fetching it.

## What I could not check

- The Windows port's code directly; this plan is written from the package 3 diff and Xu's commit. Step 1 settles where every size check sits.
- `scg_slack`'s value in the port, which sets the allowance and so the duplication fraction. If it is above 0.5, recheck that T3a's merged bin still reads above 0.10.
- How the in-loop eukaryote list scores on haptophytes and cryptophytes (*Emiliania*, *Guillardia*), which no tier covers. If their present count falls under 20, the gate would keep them at 45 Mb. The pilot manifests' `euk_present` column will show this on the first real runs.
