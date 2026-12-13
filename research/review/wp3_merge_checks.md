# Package 3 review items A to D: results (2026-12-13), and merge

- A, copy cap: legacy cap max(1.8*median, median+4) kept. T1, T3a, T3b bins identical to the tighter cap (T1 98.79/98.33). New T3c (O. tauri + ~1/3 O. lucimarinus, 30x): legacy cap separates them, 99.66/99.19 and 94.37/99.94; the tighter cap merges them and loses both.
- B, speed: euk_vec vectorised and cached. T4 solver time on 446 s / 435 s vs off 462 s / 435 s. Bins identical.
- Note 1: median summed weight per present eukaryote marker in the main bin: T1 1.000, T4 0.679 (under 0.8).
- C: new test checks the five merge cases in Python and through Rust, including bucket_pair_terms_par; all pass. Debug assertion and scg_names NumPy type added.
- D, T7: on 79.56/78.03, off 79.56/78.04 (0.01 pt).
- Merge: windows-port at 559b309. --algae enables euk_markers and errors if the filtered universal list is missing. Unit tests 95 pass, same 14 pre-existing failures. T1 98.79/98.33.
- Package 4: patch hash matched; applied on algae/wp4-ceiling (8b08ace). One conflict in run.py --algae settings, both sides kept (45/150 Mb ceilings + markers on). Release build clean, cargo test passes, suite 99 pass incl. 4 new tests, same 14 failures. S/P/M/H runs not started.

## For the reviewer
- may_hold_two_eukaryotes now fires on single algae under the legacy cap: T1 duplication 6.9 vs limit 6.5; 6.6 to 7.9 in T3a/T3b/T3c; T7 10.04. A real pair in one bin scored 22.7 (T3c, penalty off). Flag is report-only; limit unchanged.
- Pre-existing Python/Rust difference: two bacteria with >= 8 duplicated markers can differ in the 15th digit in the Rust bucket kernel (summation order). Left alone; new test tolerates it in the bacterial case only.
