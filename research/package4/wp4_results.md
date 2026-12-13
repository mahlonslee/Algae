# Package 4 results (2026-12-13), branch algae/wp4-ceiling at cce8be9 (was 508af60)

Chosen ceiling: 200 Mb (all P1, P2, P4, P5, M1, M2 pass at 200). Not merged into windows-port; awaiting review.

Completeness / purity (%):

| Test | 150 Mb | 200 Mb | Pass |
|---|---|---|---|
| S1 T6, T6s, without --algae | identical to package 3 | n/a | yes |
| S2 six sets, confirmed ceiling held at 45 Mb | identical to package 3 at 45 Mb | n/a | yes |
| S3 Python vs Rust, T1, T3a, T4 | identical | n/a | yes |
| S4 unit tests | 99 pass, same 14 failures | n/a | yes |
| P1 T4 Chlamydomonas | 98.53/100, confirmed (52 markers, dup 0.088) | same | yes |
| P1 at 45 / 80 Mb (recorded) | 45.9/100 in 2 pieces / 81.2/100 in 2 pieces | n/a | n/a |
| P1 solver time, idle PC | 456, 450 s | 460, 460 s | yes (package 3: 461, 457 s) |
| P2 T5 Arabidopsis 2x | largest bin 12.9 Mb, O. tauri unchanged | same | yes |
| P3 T5e Arabidopsis 30x | no mixed bin; O. tauri 93.66/98.28 (same as package 3) | same | yes |
| P4 T9 marker-poor mixture | largest bin 6.6 Mb | same | yes |
| P5 T1, T2, T3a, T3b, T3s | identical to package 3, no bin over 45 Mb | same | yes |
| M1 T4d Chlamydomonas 60x | 99.46/100; assembly 20 min, peak 31.8 GB; solver 8 min, 1.08 GB | same | yes |
| M2 T4 memory | pipeline 11.73 GB, solver 1.04 GB, unchanged | same | yes |
| H1 T7 diatom (once, at 200) | n/a | 79.56/78.03, identical to package 3 | yes |

## For the reviewer
- T5e: package 4 leaves Arabidopsis as a confirmed 80.5 Mb bin (68% complete, 2 pieces); package 3 kept it whole (117 Mb, 99.3%). The plant seems stopped near 80 Mb although confirmed; cause not found. Host filter removes it later anyway. The lower O. tauri score in T5e is the same in package 3.
- T9 never exceeded 45 Mb even with package 3's 150 Mb limit, so it did not exercise the new gate.
