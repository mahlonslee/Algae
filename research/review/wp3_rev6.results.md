# Package 3 (Revision 6) results, euk_markers on, filtered marker lists

Completeness / purity, %.

| Test | Package 2 | Package 3 |
|---|---|---|
| T3a, two algae 1:1 | neither recovered | 97.59/97.96 and 95.23/98.22 |
| T3b, two algae 1:2 | 98.71/100 and 98.72/99.85 | identical |
| T1, one alga | 98.79/98.33 | identical |
| T2, Nannochloropsis | 76.97/77.98 | identical |
| T3s, two strains of one species | one bin | identical |
| T4, Chlamydomonas | 98.31/100 | identical (solver peak 1.02 GB) |
| T5, T6, T6s | n/a | identical |
| T7, diatom (hold-out) | not run | 79.56/78.04, recognised as diploid |

## Checks
- euk_gamma = 0: byte-identical to package 2 on T1, T2, T3a, T3b, T3s, T5, T6, T6s (T4 not run this way).
- Switch off: T1, T3b, T3s, T5, T6, T6s equal baseline.
- may_hold_two_eukaryotes: set on a deliberately merged T3a bin (59 present, duplication 31.55); off in every run with the penalty on, including T1, T4, T7.
- Python vs Rust: identical on T1, T3a, T3b, T6s.
- Unit tests: 94 pass, 14 fail (same 14 pre-existing failures that need Xu's data).

## Notes for the reviewer
- Tighter eukaryote copy cap costs a little on T3a: with the old cap and old rule it was 97.79/99.54 and 96.81/98.25. Not yet isolated which of the two changes caused it.
- T7 has now been used once as the hold-out; it must not guide tuning.
- algae/wp1a-blind was merged into algae/wp3-merge (filtered lists used everywhere). Both local.
- Nothing merged into windows-port or pushed. --algae does not yet enable euk_markers; would add at merge if the review agrees.
