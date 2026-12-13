# Package 4: the evidence-gated genome size limit

Code for [package4-ceiling-plan.md](../package4-ceiling-plan.md), written 2026-12-13. It is a single patch, [wp4_ceiling.patch](wp4_ceiling.patch), for the solver repo on the PC (`C:\LLM Projects\Algae_ID\mag-research`). That repo is a local copy of Xu's code with no GitHub remote, so this patch is the handover, the same way package 3 was delivered.

**Do not apply it until the merge fix (package 3, review items A to D) is merged into `windows-port`.**

## What it does

- A bin may grow past 45 Mb only when the eukaryote markers show it is one eukaryote. It must be eukaryote-positive, have at least 20 markers present, and have duplication beyond ploidy of at most 10% of them. Such a bin gets `max_genome_bp_euk_pos`. All other eukaryote-like bins stay at 45 Mb, and bacteria stay at 16 Mb.
- `--algae` now sets 45 Mb plus a 150 Mb confirmed ceiling. Add `--set max_genome_bp_euk_pos=200e6` for the 200 Mb runs. If `euk_markers` is off, it prints a warning, because then no bin can be confirmed.
- The soup-split size trigger is 78% of the raised ceiling for confirmed bins (117 Mb at 150, 156 Mb at 200). Every other bin keeps the literal 35 Mb.
- The same per-bin ceiling is used by the bucket sub-core move (the receiving bin) and by the eukaryote rejoin (the host). The rejoin was capped at the 150 Mb setting before. Without this change, the new 45 Mb default would have stopped the rejoin from adding pieces to *Chlamydomonas*.
- **Manifest:** each bin gets `size_ceiling: {ceiling_mb, euk_present, euk_dup_frac, euk_confirmed}` when `euk_markers` is on. Each bin over 45 Mb also gets a `[ceiling]` log line.
- **T4 refusal log:** `split_soup_round` now logs why it did not split a bin over 45 Mb. This answers the plan's open question about the T4 refusal.
- **Interface:** three parameters are added at the end of `Params` and `SolverParamsC`, and the ABI version goes from 8 to 9, so the Rust library must be rebuilt. `max_genome_bp_euk_pos` defaults to 0, meaning "same as `max_genome_bp_euk`", so nothing changes unless it is set.

## Inventory (plan step 1)

These are all the size checks found in the solver, from a search for `max_genome_bp`, `35.0e6`, `45e6` and `16e6`:

- **Merge evaluators:** `engine._pair_terms`, `bucket_solver._bucket_pair_terms`, `solver.rs` merge terms and `bucket.rs` `bucket_pair_terms_par`. All four now use `size_ceiling`.
- **`engine.split_soup_round`:** the 35 Mb trigger, which is now gated as described above.
- **`bucket_solver.py`** sub-core extraction (pass B), which now uses the receiving bin's ceiling.
- **`run.py`** → `EukJoinParams.max_bp` (the rejoin), which now uses each host's own ceiling.
- **Not size limits on bins:** `replicon_filter.py` only uses `is_euk_class`, and the bucket set-level evaluations have no size check. `fork_max_bp` was left alone, as planned.

## Checked in the cloud (Linux, against a copy of `algae/wp3-merge` at 1c8a473)

- The unit and parity suite gives the same results as before on the 109 existing tests. The 24 failures in the cloud are all failures before the change too: they need Xu's data or modules that were not copied. There are 4 new tests, and all pass:
  - `test_euk_ceiling_gate`: the six cases from the plan, the exact duplication limit, and that the default changes no ceiling.
  - `test_bin_ceiling_and_soup_trigger`
  - `test_soup_trigger_follows_ceiling`: a confirmed 48 Mb alga is a split candidate at the default and not at 150 Mb.
  - `test_euk_ceiling_parity`: Rust and Python are bit-identical on pairs that are confirmed (48), positive but not confirmed (15), and confirmed over the small ceiling (48), in both `pair_terms_par` and `bucket_pair_terms_par`, and the solves match.
- `test_euk_merge_cases` now also checks `confirmed` through the Rust library.
- 36 synthetic solves (markers off, markers on, and markers on with small ceilings, on both backends) are identical before and after the patch at the default setting.
- The Rust build is clean, and `cargo test` passes.
- The patch applies cleanly with `git am -3`.

## Not checked yet (needs the PC)

The S, P, M and H test runs from the plan, the Windows build, and wall time and memory.

## On the PC, after the merge fix lands

```
cd "C:\LLM Projects\Algae_ID\mag-research"
git checkout windows-port
git checkout -b algae/wp4-ceiling
git am -3 <path>\wp4_ceiling.patch
cd crates\bm-onephase && cargo build --release
```

If `git am -3` reports a conflict, it will most likely be in `euk_merge_terms` / `EukMatrix::terms` (review items A and B touch nearby lines). The change there is small: return a third value, `confirmed`.

Then run the plan's tests in its order (S1 to S4, P1 to P5, M1, M2, then H1 once at the chosen value), using `--algae` and `--algae --set max_genome_bp_euk_pos=200e6`. For S2, use `--algae --set max_genome_bp_euk_pos=45e6`. Choose 200 Mb only if P1, P2, P4, P5, M1 and M2 all pass at 200.
