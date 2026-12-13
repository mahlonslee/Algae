# Review of package 3 (Revision 6), branch algae/wp3-merge

Reviewed 2026-12-12 from the three trimmed diff files and the results table in this folder, against Xu's commit `e03c9bf`. I did not see the bodies of `test_euk_merge_terms` and `test_euk_markers_parity` (marked "unchanged from the earlier diff", which was never delivered in full).

## Verdict

**Approve the design and the code, with four items to close before merging into `windows-port` and before `--algae` turns `euk_markers` on.** None of the four needs a redesign.

What is sound:

- Keeping eukaryote markers in their own table (`ek_ptr`, `ek_id`, `ek_w`, `EukMatrix`), not as extra columns of the marker matrix, is better than the plan's design. No existing reader can see them, which is why switch-off and `euk_gamma = 0` are byte-identical.
- The fine sweep is untouched apart from the shared class helper, as planned.
- The Rust and Python penalty functions compute the same thing in the same order (`np_sum_f64`, `np_dup_sum`), and the two early-exit shortcuts differ in form but agree in result: any pair one side skips cannot be eukaryote-positive on the other.
- New parameters are appended to the end of `SolverParamsC` on both sides and the ABI version is bumped, so a stale library is caught.
- The feature cache key includes the marker list, cutoffs and profiles.
- `may_hold_two_eukaryotes` is report-only.

## Must close before merge

### A. The tighter paralog cap has a blind spot, and the evidence favours the old cap

`nonparalog_marker_mask` drops a eukaryote marker when its total across the whole sample exceeds `max(1.5 * median, median + 0.6)`. With one complete alga the median is 1 and the cap is 1.6. If the sample also holds a second eukaryote that is only partly assembled, every marker the two share totals about 2 and is dropped. Those are exactly the markers that would show a collision, so the penalty goes blind between a complete alga and a partial one. Two complete algae (T3a) are not affected because the median becomes 2.

The results table also shows the old cap with the filtered list was at least as good: T3a 97.79/99.54 and 96.81/98.25 against 97.59/97.96 and 95.23/98.22 now, and T3b equal. The tighter cap was my amendment (Revision 6, item 3), made before the filtered list was in use; the filter already removed most multi-copy markers (23 of 114 down to 8 of 65).

Do this:

1. Rerun T1, T3a and T3b with the current rule (amendment 1) and the legacy cap `max(1.8 * median, median + 4)` for eukaryote columns.
2. Add tier T3c: *O. tauri* at 30x plus about a third of the *O. lucimarinus* chromosomes at 30x. Run it with both caps.
3. Keep the legacy cap if T1 stays at 98.79 and T3a and T3b are no worse than now. If T1 drops, report the numbers; do not invent a third cap.

### B. `euk_vec` loops over unitigs in Python

`euk_vec` runs `for u in nodes` and is called from `euk_set_cost` inside `_eval_sets_merge_df`, `_eval_sets_merge_df_stats` and `_eval_single_merge_df`. The stats variant exists so that per-set sums are computed once, but `euk_set_cost` recomputes both vectors for every pair of groups. On a 100 Mb bin that is a large Python loop, repeated.

Do this: precompute a boolean "carries a eukaryote marker" per unitig in `prepare`; in `euk_vec` filter `nodes` with it and use one `np.add.at` over the repeated owner index; store the vector in `_set_stats` so the stats variant reuses it. Then report T4 solver wall time with the switch on and off. Limit: at most 10% slower.

### C. Unit tests I could not see

Confirm, by name, that these cases are asserted, in Python and through the Rust library: two haploid algae are penalised; an alga and its own piece are not; a diploid with copy-2 stems and its own piece are not; two diploids are; a bacterial pair gets `(False, 0.0)`. Confirm the parity test drives the bucket path (`bucket_pair_terms_par`) with eukaryote-positive pairs, not only `pair_terms_par`.

### D. T7 has no comparison

79.56 / 78.04 with nothing beside it cannot be judged. Run T7 once with `euk_markers` off (same code) and record both rows. This is a comparison, not tuning, so the hold-out rule is not broken. If package 3 lowered either number by more than 0.5 points, stop and report.

## Notes, no change requested

1. **Partial hits weaken the penalty.** A shared marker costs `wA + wB - allow`. Two full hits give 0.6; two hits of weight 0.7 give nothing. It worked on T3a, but intron-rich or fragmented algae will score lower. Please log, for T1 and T4, the median summed weight per present eukaryote marker in the main bin. If it is under 0.8, tell me; the remedy would be to count presence rather than weight, and I would want to think about split genes first.
2. `|| pos` in the ceiling choice is redundant: above 5 Mb, eukaryote-positive already implies the sparse class. Harmless.
3. `EukMatrix::new` and `euk_matrix` index rows by `z1` with no guard for an unassigned unitig. Xu's own marker recompute does the same, so the invariant evidently holds; a debug assertion in Rust would be cheap.
4. `split_markers` returns `scg_names` as a list where the original is a NumPy array. Fine today; keep the type the same to avoid surprises in provenance code.
5. Bumping `FEATURES_VERSION` rescans every cached sample once. Expected.

## After A to D

Merge into `windows-port`, and let `--algae` set `euk_markers = True` with the filtered universal list. The evidence-gated ceiling (package 4 hardening) is the remaining piece.
