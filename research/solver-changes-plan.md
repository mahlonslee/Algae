# Solver changes for algae: implementation plan

Written 2026-12-11 and approved by Dan the same day. **Revision 1 (2026-12-11, after package 0):** package 2 was rewritten because the baseline forensics showed the *Ostreococcus* piece split off through GC bias in read depth, not through composition. Changed parts: the fourth bullet under "How the solver treats eukaryotes today", tier T6, all of package 2, and the last section. Companion to [algae-adaptation-plan.md](algae-adaptation-plan.md) and [marker-and-tool-review.md](marker-and-tool-review.md).

Code references are to Xu's repo `ry-xu/mag-research` at commit `e03c9bf`, which I read directly. I did not read the Windows port (`C:\LLM Projects\Algae_ID`, local branch `windows-port`), so line numbers there may differ by a few lines. Search for the quoted text, not the line number.

## Summary for Dan

The plan has five work packages, done in this order. Each one ends with a test that must pass before the next starts, and each new behaviour sits behind a switch that is off by default, so bacterial results cannot change by accident.

| # | Work package | What it fixes | Touches | Effort (estimate) |
|---|---|---|---|---|
| 0 | Test kit and baselines | Gives every later change a pass or fail answer | Scripts only | 1 day |
| 1 | Scanner detection | The 71% problem. Must come first, because packages 2 and 3 are only as good as the markers | `bm-scg-m4` (Rust), small Python wrapper | 2 to 4 days |
| 2 | Reattach split-off pieces | The 0.7 Mb *Ostreococcus* piece | 2A: depth correction for GC bias, Python only. 2B: a rejoin pass after the solver, Python only | 2 to 3 days |
| 3 | Stop different algae merging | Two algae at similar depth ending up in one bin | Python and Rust solver core | 3 to 5 days |
| 4 | Raise the 45 Mb ceiling | Algae up to about 150 Mb | Parameters plus tests | 1 to 2 days |

Three findings from reading the code shaped this order:

1. **The 71% has a probable, specific cause.** The scanner scores a gene from the well-conserved blocks only and throws away the stretches between them, then compares that partial score with a BUSCO cutoff that was calibrated on whole proteins. It also cannot join two blocks that are less than 30 bp apart, which is what a small insertion or deletion inside an exon looks like. Before the cutoff fix, 96% of markers had at least a weak match, so the genes are being found and then under-scored. Package 1 starts by proving or disproving this before changing anything.
2. **Real HMMER runs on native Windows.** `pyhmmer` (the HMMER library packaged for Python) publishes Windows builds; I checked PyPI today (version 0.12.3). The earlier plan assumed HMMER was Unix-only. This gives us an exact reference score for every marker, which makes package 1 measurable and gives a fallback if the scanner cannot be fixed.
3. **Xu's code already contains a pattern for reattaching pieces.** His diploid guard has a "sibling join" that runs after the solver and rejoins halves of one genome. Package 2B copies that pattern for algae with BUSCO evidence, so it needs no change to the solver core and can be tested on the *Ostreococcus* output already on the PC.
4. **(Revision 1) The piece split off because of GC bias.** In this library, read depth falls from about 108x to 11x as GC content drops, so the low-GC part of the genome looked like a different organism at 15x beside the main bin at 93x. The solver measures this bias but only uses it to widen its tolerance, and caps it far below what this sample needs. Package 2A corrects depth for GC before the solver runs, which fixes the cause; 2B remains as the safety net.

One risk to know about before approving: package 3 changes the solver's inner logic in both its Python and Rust versions, which Xu keeps bit-identical with a parity test. It is the only package that can affect bacterial binning, and it is where a Fable review of the finished diff is worth the allowance. Packages 0, 1, 2 and 4 are routine work for Opus 5.5.

## How the solver treats eukaryotes today

Background for whoever carries this out.

- **Markers.** `features.py` `_run_bm_scg` (line 199) passes four `--bank` arguments to the scanner: bacterial and archaeal profiles only. The scanner's `euk` and `organelle` bank types exist but are never passed.
- **Marker matrix.** The solver keeps `MK`, a dense table of polymers by markers (`engine.py` line 1008, Rust `solver.rs` field `mk`). Each marker column carries two flags, `mk_is_bac` and `mk_is_ar`. Copy-2 unitigs count a marker twice.
- **Eukaryote rule.** A bin is "sparse-SCG eukaryote" when `(bp > 5 Mb and nbac < 38 and nar < 15) or (bp > 3 Mb and nbac < 20 and nar < 11)`. This exact expression is copied into eleven places:
  - `engine.py`: `_scg_cost` (line 1344), `_pair_terms` (2119), strain fork (3011), `split_soup_round` (3075)
  - `bucket_solver.py`: lines 582, 992, 1157
  - `replicon_filter.py`: `_strain_load` (965)
  - Rust `solver.rs`: `scg_cost_fast_sub` (2537), merge terms (4823)
  - Rust `bucket.rs`: line 865
- **What the rule does.** For such bins the duplicate-marker penalty `cs` is set to zero and the size ceiling becomes `max_genome_bp_euk` (45 Mb) instead of 16 Mb. Exceeding the ceiling adds 1,000 to the merge cost, which is a hard veto.
- **Other size limits tied to the ceiling.** `split_soup_round` tries to split any single-sample bin of 35 Mb or more (literal `35.0e6`, line 3077). `bucket_solver.py` line 1675 uses `max_genome_bp_euk` when moving sub-cores.
- **GC bias is measured but barely used (revision 1).** `_calibrate_depth_uncert` in `engine.py` (line 541 onward) fits a per-sample slope of log depth against GC from linked unitig pairs and clips it to plus or minus 3 (line 625). The slope is not used to correct depth. It only widens the depth variance in `_merge_depth_cost_uncert` (line 1872), which serves the completion rounds; the main merge round's `_merge_depth_cost` (called at line 2153) ignores it. The *O. tauri* library needs a slope near 14. Result, from the package 0 forensics: main bin 93x, piece 15x, depth term 229 nats against the merge, composition term only 20, even though 130 direct graph links join the two.
- **Composition can also veto a true merge.** In `_pair_terms` the composition term `c_seq` is capped by an "island cap" that grows with the square of the smaller bin's size, and with one sample `s1_knn_seq_guard` refuses any merge between unlinked bins when composition disagrees. It was not the cause on T1, but chromosomes 2 and 19 of *O. tauri* do have unusual GC content (Xu's comment at `bucket_solver.py` line 1590 names chr19), so it can matter in other samples.
- **Diploids.** A heterozygous diploid is stored as one polymer at haplotype depth with copy-2 stems, so almost every marker counts twice. Xu handles this after the solver (`replicon_filter.py` `DiploidParams`, `diploid_signature`, `diploid_join`). Any in-solver eukaryote marker penalty has to allow for it, or it will tear diatoms apart.
- **Backends.** The Rust library is the default. The Python version is a fallback that `test_rust_parity.py` holds bit-identical. Parameters cross the boundary in a C struct (`rust_bridge.py` line 77 onward, `SolverParamsC`), whose field order must match the Rust side exactly.

## Ground rules for all packages

1. Work on the PC in a new local branch per package, cut from `windows-port` (`algae/wp0-testkit`, `algae/wp1-scanner`, and so on). Merge a package into `windows-port` only after its exit test passes.
2. Every new behaviour is controlled by a parameter that defaults to the current behaviour. With the switches off, outputs on the bacterial regression sample must be byte-identical to the baseline. Check this at the end of every package.
3. One change at a time. Run the test kit after each, and append a row to `results/solver_changes_log.tsv` (date, branch, commit, change, each tier's numbers). Never overwrite earlier rows.
4. Do not tune on the hold-out sample (tier T7 below). It is run once per package, at the end.
5. If a step's result contradicts this plan's assumption, stop that package and report. Do not improvise a redesign. The decision points marked **Review** are where the plan expects to be corrected.
6. Embeddings stay off for algae (`use_uemb = False`), as already decided from the pond result.

## Package 0: test kit and baselines

Goal: one command that runs every tier and prints a table.

### Tiers

| Tier | Input | Purpose | Truth |
|---|---|---|---|
| T1 | *O. tauri* culture `SRR38913340` (already on the PC) | Reattachment; organelles stay separate | Reference `GCF_000214015.3` (already on the PC) |
| T2 | Hawaii pond `SRR10519209` (already on the PC) | A 30 Mb alga among bacteria stays one bin | *N. oceanica* reference (already on the PC) |
| T3 | Simulated mix of two related picoalgae, for example *O. tauri* plus *O. lucimarinus*, at depth ratios 1:1 and 1:2, about 30x each | Different algae must not merge | The two references |
| T4 | Simulated *Chlamydomonas reinhardtii* (about 111 Mb, GC-rich, intron-dense) at 25x plus three bacterial genomes | Ceiling raise, memory, intron-rich marker detection | Reference |
| T5 | T1 reads plus simulated 2x coverage of a large plant genome (for example *Arabidopsis*, about 135 Mb) | A low-coverage host must not grow into one giant "eukaryote" bin | References |
| T6 | Real bacterial mock community `DRR466867` (18 gut bacteria), replacing the simulated stand-in used so far (revision 1). Ask Dan before downloading | Bacterial regression | Baseline output, plus the 18 references if available |
| T7 | Hold-out: one more public algal culture run from a different lineage (a diatom such as *Phaeodactylum tricornutum* is ideal because it is diploid) | Final check only, never tuned on | Reference |

Reference genomes are a few hundred MB in total. Ask Dan before downloading, as before.

### Steps

1. **Read simulator.** Write `tools/sim_reads.py`: paired 150 bp reads, 350 bp mean insert, uniform coverage, 0.5% substitution errors, fixed random seed. About 40 lines of NumPy. No external simulator is needed on Windows.
2. **Scorer.** Take the reference-comparison script used for the first two tests (the one that produced "94% of the published genome at 98.3% match"), make it take a list of references, and freeze it: record its SHA-256 in the log and do not edit it afterwards. For every bin it reports, per reference, the share of the reference recovered and the share of the bin that belongs to it.
3. **Metrics per tier.** Largest share of each reference in one bin (completeness), purity of that bin, number of bins holding more than 5% of the same reference (fragmentation), number of bins holding more than 5% of two references (merges), peak memory, wall time.
4. **Baselines.** Run T1 to T6 on unmodified `windows-port` and record the table. T1 should reproduce 12.2 Mb plus a 0.7 Mb piece; T2 a single 30.3 Mb bin.
5. **Forensics on the T1 piece.** Before designing thresholds, print for the pair (main bin, 0.7 Mb piece): depth ratio, number of graph, paired-end and bridge links between them (`replicon_filter._cross_links`), composition distance, and each term of the merge cost from `_pair_terms` (`cd`, `c_seq`, `cs`, `size`, `copen`, and whether the pair was a graph candidate or a nearest-neighbour candidate). Record them in the log. Package 2's thresholds are set from these numbers. (Done; the result led to revision 1 of package 2.)

Exit test: the table exists for T1 to T6, the T6 run is reproducible to the byte on a second run, and the forensics numbers are recorded.

## Package 1: scanner detection (`bm-scg-m4`)

Goal: at least 95% of the markers that real HMMER finds in the *O. tauri* reference genome, at least 90% in *Chlamydomonas* and in a diatom, with no rise in false or duplicated hits.

### How the eukaryote scan works now (`hmm.rs`, `scan_spliced_euk`, line 860)

1. Translate each contig in six frames. Find seeds: four consecutive residues matching a profile's top three residues per column.
2. Extend each seed without gaps (`xdrop_diagonal`) into a block. Keep blocks of at least 14 residues and 15 bits.
3. Chain blocks of the same profile along the DNA. A link is refused if the blocks are less than 30 bp apart, more than 8,000 bp apart, overlap in the profile by more than 12 columns, or skip more than 80 profile columns. A link gets a bonus when GT or GC and AG are found anywhere within 18 bp of the block ends.
4. Keep only the single best chain per profile, per strand, per contig. Concatenate the blocks' residues, score the result with an approximate Forward algorithm (`forward_null2_bits`), and accept if the score reaches the BUSCO cutoff.

Intronless genes also go through the prokaryote path (`scan_orf`), which scores a whole open reading frame.

### Suspected causes of missed markers, most likely first

| # | Cause | Why I suspect it |
|---|---|---|
| A | The scored protein is only the concatenated blocks. Residues between blocks are dropped, so the score is lower than a whole-protein score, but the BUSCO cutoff assumes a whole protein | 96% had a weak match and only 71% pass official cutoffs |
| B | Two blocks in the same exon separated by a small insertion or deletion are less than 30 bp apart and cannot be chained | The `dna_e + 30 > dna_s` rule at line 940 |
| C | The approximate Forward score may run lower than HMMER's | It is a custom reimplementation with simplified entry and exit probabilities and its own bias correction |
| D | Exon ends are not trimmed to the real splice sites, so a few residues are lost or wrong at each junction | `check_splice_junction` only looks for the motifs nearby |
| E | Exons shorter than 14 residues, or below 15 bits, are never seen | Thresholds at line 912 |
| F | When hits of two profiles overlap, the one with more raw bits wins, even if the other is further above its own cutoff | `dedup_and_sort_hits`, line 1041 |
| G | Only one chain per profile, strand and contig, so a second copy on the same contig is invisible | Matters for duplicate counting more than for completeness |

### Steps

1. **Build the truth table.** Install `pyhmmer` in the project's Python (`pip install pyhmmer`). For *O. tauri* `GCF_000214015.3`, download the annotated proteins and the GFF from NCBI. Run `pyhmmer.hmmsearch` with the green-algae BUSCO profiles against the proteins, apply the BUSCO `scores_cutoff`, and write one row per marker: best protein, HMMER score, cutoff, gene coordinates, exon count. This is the list of markers that are truly present, with their true scores.
2. **Classify every miss.** Run the scanner on the reference genome with the cutoff temporarily lowered to 30% of the official value, and write the stitched protein of every hit to a file (add an `--emit-aa <path>` option; this is needed again in step 5). For each truth marker, assign one outcome: found at official cutoff; found but under cutoff with full profile coverage (cause C); found but under cutoff with partial coverage (causes A, B, D, E); beaten by another profile (cause F); no hit at all (seeding). Tabulate outcomes against exon count.
3. **Check score calibration directly.** Take the truth proteins, back-translate each to DNA with one fixed codon per residue, and scan them. Here gene structure cannot be the problem, so the scatter of scanner score against HMMER score isolates cause C. Record the slope and the share of proteins that fall below cutoff.
4. **Review.** Report the tables from steps 2 and 3 to Dan's thread before coding fixes. If the dominant outcome is not A, B or C, this package's fix list needs rethinking.
5. **Fixes, one at a time, each re-measured with step 2.** Apply in this order and stop when the goal is met.
   1. *Span fill (A, B).* After the chain is chosen, wherever consecutive blocks are in the same reading frame with no stop codon between them, score the whole translated span from the first block's start to the last block's end instead of the concatenated fragments, and allow such blocks to link at any distance from 0 bp. Blocks in different frames or separated by a stop codon keep the current intron logic.
   2. *Outward extension (A).* Extend the first and last block outwards in frame to the next stop codon or 60 residues, whichever comes first, before scoring. Forward is a local score, so extra flank does not hurt.
   3. *Rescore with real HMMER (C).* If step 3 showed a calibration gap: have the scanner emit candidates at 50% of cutoff with `--emit-aa`, and in the Python wrapper rescore those proteins with `pyhmmer` and apply the official cutoff there. This is a few thousand short proteins per sample and takes seconds. Keep the scanner's own score as a pre-filter only.
   4. *Compare by score over cutoff (F).* In `dedup_and_sort_hits`, when two hits of different profiles overlap, keep the one with the higher ratio of score to its own cutoff.
   5. *Splice-site refinement (D).* At each intron link, try every GT or GC donor within 18 bp of the upstream block end and every AG acceptor within 18 bp of the downstream block start, keep only frame-consistent pairs, and choose the pair whose joined residues score best against the profile columns at the junction.
   6. *Missing-exon rescue (E).* Where a chosen chain skips more than 15 profile columns between two blocks, rerun the block search in the DNA between them for those columns only, with the minimum block length lowered to 8 residues.
   7. *Several chains (G).* Report up to three non-overlapping chains per profile, strand and contig, each scored independently.
6. **Fragment hits for the solver.** The solver weights a hit by the share of the profile it covers (`features.py` line 250), so partial genes are useful to it. Add a scanner option `--min-cutoff-frac f` (default 1.0) that accepts a hit at `f` times the cutoff when it covers at least 40% of the profile. The solver scan will use 0.6; completeness reporting keeps 1.0.
7. **False-hit checks.** Scan (a) three bacterial genomes and (b) the *O. tauri* genome with each chromosome reversed without complementing. Both must give hits for under 1% of profiles at official cutoff and under 3% at the solver's 0.6 setting. Duplicated markers on the reference genome must not exceed the pyhmmer truth by more than one percentage point.
8. **Wider validation.** Repeat steps 1 and 2 (without re-tuning) on *Chlamydomonas reinhardtii* and *Phaeodactylum tricornutum* reference genomes and annotations.
9. **Keep Xu's self-test passing** (`bm-scg` built-in test, which asserts the three-exon synthetic gene is recovered) and add one unit test per fix: a synthetic gene with an in-exon 6 bp insertion for fix 1, and a two-profile overlap for fix 4.

Exit test: detection against pyhmmer truth is at least 95% on *O. tauri* and at least 90% on the other two; step 7 passes; bacterial marker output on T6 is byte-identical to baseline.

Fallback if detection stalls below 85% on the intron-rich genomes after fixes 1 to 6: stop and report. The alternative is to build `miniprot` (the protein-to-genome aligner that compleasm uses) as a native Windows program with the MinGW-w64 compiler and pair it with `pyhmmer`. I have not verified that `miniprot` compiles that way; treat it as a half-day trial, not a certainty. It would also restore a near-standard completeness score, which the adaptation plan lists as a loss from staying on Windows.

## Package 2: reattach split-off pieces (revision 1)

Goal: on T1 the low-GC 0.7 Mb piece ends up in the main bin, and nothing foreign is attached on T2, T3, T5 or T6.

What package 0 showed: the piece was refused on depth (93x against 15x, 229 nats), caused by GC bias in the library, with 130 direct graph links to the main bin and none from the largest bacterial bin. So the package now has two parts. 2A removes the cause before the solver runs. 2B is a rejoin pass after the solver for whatever 2A leaves behind, with a depth test that understands GC bias.

### 2A: correct read depth for GC bias before the solver

**Design.** The solver models the reads on unitig `u` in sample `s` as depth times an exposure `E[u, s]`. Multiply the exposure by the expected GC effect, `E[u, s] *= exp(slope[s] * (gc[u] - gc_ref[s]))`, where `gc_ref[s]` is the exposure-weighted mean GC of the sample. Every depth term in both backends then sees GC-corrected depth, and no Rust code changes, because exposure is an input. A log-linear correction is a first-order model; real bias curves bend, which is why 2B still exists.

New parameters, all defaulting to today's behaviour:

| Parameter | Default | Algae setting | Meaning |
|---|---|---|---|
| `gc_slope_cap` | 3.0 | 20.0 | Replaces the literal clip at `engine.py` line 625 |
| `gc_exposure_correct` | `False` | `True` | Apply the correction to exposure |
| `gc_correct_min_slope` | 3.0 | 3.0 | Only correct samples whose fitted slope exceeds this in size. Below it, the existing variance bar is enough, and the sample is left byte-identical |

**Steps.**

1. In `_calibrate_depth_uncert`, replace the literal 3.0 with `P.gc_slope_cap` and also record the unclipped slope and the number of unitig pairs it was fitted on in `info`.
2. Check the fit on T1 before using it: the slope should come out near 14, matching the forensics from raw reads. If it is far off (below 8 or above 20), stop and report. The fit uses neighbouring unitig pairs whose GC differs by at least 0.03, and it has never been asked to measure a slope this steep.
3. In `engine.prepare`, after the calibration call (line 646), apply the exposure correction when `gc_exposure_correct` is on and the slope's size is at least `gc_correct_min_slope`. When the correction is applied, set the slope passed on as the variance bar to zero for that sample, so the same effect is not allowed for twice. Make sure the corrected exposure is what reaches the Rust solver (`rust_bridge.py`, where `E` is handed over).
4. Check every other reader of `nd.E` and `ctx.E` (`replicon_filter.py` depth features, `diploid_signature`, the readout's reported depths) and decide for each whether it should see corrected or raw exposure. Rule: anything that compares depths between unitigs uses corrected; the depth written to the output manifest reports both.
5. Unit test: a synthetic two-sample graph where depth follows `exp(12 * gc)`; with the switch on, two polymers of one genome at different GC get a depth cost near zero, and with it off the cost is large.
6. Run T1, T2, T3, T5, T6.

**Exit test for 2A.** T1: the main bin holds at least 98% of the reference, purity no lower than baseline, and chloroplast and mitochondrion still separate. T2 and T3: no algal bin loses more than 0.5 points of purity or completeness. T6: byte-identical with the switch off; with it on, either the sample's slope is under 3 (so nothing changes) or no bin over 500 kb changes membership by more than 1%.

**Review** if 2A helps T1 but harms T2 or T6. The likely reason would be a slope fitted mostly on one abundant organism and applied to all. The fallback is to keep 2A off and rely on 2B.

### 2B: rejoin pass after the solver

A new pass in `replicon_filter.py`, placed next to `diploid_join` (called at line 1492) and built the same way: it works on the candidate bins after the solver, joins a piece to a host when the evidence passes, re-walks the union with the readout tracer, and logs every decision in the manifest. No solver or Rust code changes. Build it even if 2A passes T1 on its own.

#### Marker evidence

1. Scan the candidate bins' contigs with the lineage BUSCO set, not the small universal set. A 0.7 Mb piece of a 13 Mb genome holds about 5% of the markers: roughly 6 from the universal set but 70 or more from a green-algae set. The scan runs on bins only, so the larger set costs seconds.
2. Choosing the lineage set: scan each bin over 3 Mb with the universal `eukaryota` set first; for bins with at least 20 universal markers, scan with each algal lineage set on disk and keep the one with the most hits.
3. **Hold-out rule.** Split each lineage set in two by a hash of the BUSCO identifier, the same way `_compat.py` splits `bac120`. The join uses one half. Completeness reporting uses the other half. This keeps Xu's discipline that the markers which guide binning never grade it.
4. For host A and piece B on the same marker half, let `k` be the number of markers present in B, `c` the number of those also present in A, `pd` A's detected completeness (the chance a marker of a different alga collides with A), and `ps = 0.05` (the chance for the same genome, from paralogs and split genes). The evidence in favour of "different genomes" is

   `BF = c * ln(pd / ps) + (k - c) * ln((1 - pd) / (1 - ps))`

   With `pd = 0.7`, each non-colliding marker contributes about -1.15 and each collision about +2.64. A true piece with 70 markers and 3 collisions scores about -69. A different alga with 70 markers and 49 collisions scores about +105.

#### Depth evidence that allows for GC bias

Plain depth agreement is no longer required. B's depth is consistent with A when any one of these holds, per sample, and it must hold in every sample:

| Test | Passes when | Notes |
|---|---|---|
| D1. Plain | Absolute log ratio of mean depths is at most 0.30 | The ordinary case. Use GC-corrected depths when 2A is on |
| D2. Junction continuity | Over direct graph links between a unitig of A and a unitig of B, both at least 300 bp with at least 5 reads, there are at least 10 such links and the median absolute log depth ratio across them is at most 0.40 | Neighbouring sequence has similar GC, so depth is continuous across a real junction whatever the bias. Model-free |
| D3. GC trend | Fit log depth against GC inside A alone (unitigs of at least 2 kb, grouped in 1% GC bins holding at least 50 kb, at least 5 bins spanning at least 0.04 of GC; slope by the median of pairwise bin slopes). Extend the line to B's GC bins. The length-weighted median absolute residual of B is at most 0.60 | Asks whether A's own trend predicts B. Looser tolerance because it extrapolates |

D2 and D3 are logged even when D1 passes. If A's GC range is too narrow for D3, use the sample-wide slope from 2A step 1 in its place.

#### Join rule (new `EukJoinParams`, default `join = False`)

Host A must have at least 3 Mb and at least 20 lineage markers. Piece B must have at least 50 kb, be no larger than A, and not be a closed circle. B joins A when all of these hold:

| Condition | Starting value | Why |
|---|---|---|
| Depth evidence | D1, or D2, or D3 as above. When only D3 passes, D2 must not have failed with 10 or more links | Same genome, same copy number, allowing for GC bias |
| Link count | At least 20 graph, paired-end or bridge links to A (`_cross_links`). T1 has 130 | Physical evidence. Now required for every join, because depth alone can no longer be trusted in biased libraries |
| Link specificity | Links to A are at least 5 times the links from B to any other bin over 100 kb | A piece wired equally to two bins is a repeat or a chimera |
| Marker evidence, when B has 3 or more markers | `BF` at most -3 | Complementary markers |
| Marker-poor pieces, fewer than 3 markers | D2 must be the passing depth test, with at least 30 links | Chromosome 19 carries few conserved genes |
| B is not bacterial | At most 3 bacterial or archaeal in-loop markers per Mb | Xu measured 6 or more per Mb for any prokaryote fragment (`DiploidParams.max_mk_per_mb`) |
| A's marker duplication does not rise | Increase at most 0.02 | |
| Combined size | Under the eukaryote ceiling in force | |

Composition is not a condition. Record it in the log.

If B passes for two hosts, do not join; log it as ambiguous. Process hosts largest first, and re-evaluate after each join.

The case this rule must refuse is a low-GC bacterium at low depth sitting beside a high-GC alga at high depth, which D3 alone could accept. The link count, link specificity, marker collision and bacterial-density conditions are what stop it. T2 and T6 are the tests.

#### Steps

1. Add `EukJoinParams` and `euk_join()` beside `DiploidParams` and `diploid_join()`. Reuse `_cross_links` and the re-walk code path of `diploid_join`.
2. Add the three depth tests as separate functions that each return a pass flag and the numbers behind it.
3. Add the bin-level marker scan and the hash split in a small module of their own, so package 3 can share them.
4. Write the manifest record `euk_joins`: host, piece, sizes, D1 to D3 results, links to A and to the next-best bin, `k`, `c`, `BF`, composition distance, joined or the first failed condition.
5. Unit tests with synthetic inputs: complementary linked piece joins on D1; GC-biased linked piece joins on D2; colliding piece is refused; unlinked piece is refused whatever its depth; bacterial-density piece is refused; ambiguous piece is refused; marker-poor piece passing only D3 is refused.
6. Run 2B alone on the baseline T1 output (2A off) to confirm it rejoins the piece by itself, then run T1, T2, T3, T5, T6 with 2A and 2B both on.

**Exit test for 2B.** With 2A off and 2B on, T1's main bin holds at least 98% of the reference, purity no lower than baseline, organelles still separate. On T2, T3 and T5 no join attaches sequence from a different reference (purity of every algal bin within 0.5 points of baseline). On T6 no join happens at all. With the switches off, T6 is byte-identical.

**Review** if the T1 piece fails a condition by a small margin: report the numbers and let the thresholds be reconsidered, instead of loosening them until T1 passes.

## Package 3: stop different algae merging inside the solver

Goal: on T3 the two algae end in separate bins at both depth ratios, with T1, T2 and T6 no worse.

Package 2 can only add pieces. Preventing a wrong merge has to happen where merges are decided. The design keeps the change as small as the code allows.

### Design

1. **Markers.** Pass the universal `eukaryota` BUSCO set to the scanner as a fifth `--bank` in `_run_bm_scg`, at the 0.6 fragment setting from package 1. Use all of it in the loop; scoring uses the held-out lineage half from package 2, so the hold-out rule still holds. Append the eukaryote markers to `scg_names` as extra columns of the existing marker matrix and add a third flag array, `scg_is_euk`, alongside `scg_is_bac` and `scg_is_ar`. Existing domain statistics select columns by the bacterial and archaeal flags, so they ignore the new columns.
2. **No bubble inheritance for eukaryote markers.** In `scan_inloop_scg_paths` the block that copies a marker to the unwalked arm of a bubble (the `inh` dictionary, line 373) must skip eukaryote columns. Otherwise the two haplotypes of a diploid alga each carry the marker and look like two genomes.
3. **Positive eukaryote class.** A polymer is "eukaryote-positive" when at least 6 eukaryote columns are present (value over 0.3). The prokaryote-penalty exemption becomes: the old sparse rule, or eukaryote-positive with `nbac < 38` and `nar < 15`. The old rule is kept so that bins the scanner cannot read behave exactly as before.
4. **Ploidy base.** For a polymer with at least 10 eukaryote markers present, the base copy number is 2 when at least 60% of them have a value of 1.6 or more, otherwise 1. This is what stops a diploid's copy-2 stems from reading as duplication.
5. **Eukaryote duplicate penalty, in coarse merges only.** For a candidate merge of A and B where the union is eukaryote-positive: `allow = max(base(A), base(B)) + scg_slack`; `new_dup` is the sum over eukaryote columns of `max(MA + MB - allow, 0) - max(MA - allow, 0) - max(MB - allow, 0)`; `free = max(1, euk_free_frac * min(presentA, presentB))`; and the cost is `cs_euk = euk_gamma * max(new_dup - free, 0)`. Start with `euk_gamma = 4.0` nats and `euk_free_frac = 0.05`. Two complete algae share about 60 detected markers, which gives roughly 220 nats against the merge. A true piece adds zero to two duplicates and costs nothing. `cs_euk` is added where `cs` is added today.
6. **Not in the fine sweep.** The per-unitig cost (`_scg_cost`, Rust `scg_cost_fast_sub`) keeps its current behaviour apart from the class rule in point 3. At that level polymers are tiny and the eukaryote signal is too thin to help, and leaving the hot loop alone removes most of the risk.
7. **Split bins that are already merged.** In `split_soup_round`, add a eukaryote trigger: eukaryote duplication (above `allow`) of at least `max(6, 0.10 * present)`. Seed the two-way split from a pair of unitigs carrying the same duplicated eukaryote marker, as the bacterial path does. Accept the split only if it removes at least half of the duplication.
8. **All of it behind `Params.euk_markers` (default `False`)**, plus a `--algae` option in `run.py` that turns on `euk_markers` and the package 2 join, and turns off `use_uemb`.

### Steps

1. **Refactor first, with no behaviour change.** Replace the eleven copies of the sparse rule with one helper in Python (`engine.is_euk_class(...)`) and one in Rust. Do the same for the duplicate sum. Run the full Python test suite and `test_rust_parity.py`; T6 must be byte-identical. Commit this on its own.
2. Add the fifth bank, the `scg_is_euk` flag and the inheritance skip in `features.py`. Bump `FEATURES_VERSION` so cached features are rescanned. With `euk_markers = False` the eukaryote bank is not passed and nothing else changes.
3. Carry the flag to the solver: `NodeData.mk_is_euk` in `engine.prepare`, and through `rust_bridge.py` into Rust next to `mk_is_bac` (line 917 and `lib.rs` line 385). Add the new parameters to the **end** of `SolverParamsC` on both sides; a field-order mismatch corrupts every parameter after it without any error message.
4. Implement points 3 to 5 in Python `_pair_terms` and in the two `bucket_solver.py` merge evaluations. Add unit tests beside `test_piecewise_scg_and_euk_guard` (`test_engine.py` line 239): two haploid algae are penalised; a haploid alga plus its own piece is not; a diploid with copy-2 stems is not; two diploids are; a bacterial pair is untouched.
5. Implement the same in Rust (`solver.rs` merge terms near line 4786, `bucket.rs` near line 842). Extend the parity test with a small synthetic tier that contains eukaryote columns, so Python and Rust are compared on the new term too.
6. Implement point 7 in Python and, if `split_soup_round` has a Rust counterpart in the port, there too.
7. Measure memory. The marker matrix is dense, one row per unitig, and grows from 86 to roughly 215 columns, which is about 1 GB more per million unitigs. Log the unitig count and peak memory on T2 and T4. If T4 passes 40 GB, stop and report; the remedy is to store eukaryote columns sparsely, which is a larger change.
8. Run every tier with `--algae`, then T6 with and without it.

Exit test: T3 has no bin holding more than 5% of both references, at both depth ratios. T1 and T2 completeness and purity are within 0.5 points of the package 2 results. T6 is byte-identical with the switch off; with it on, no bacterial bin over 500 kb changes membership by more than 1%. Parity test passes.

**Review** (worth Fable): the finished Rust and Python diff for steps 4 to 6, before it is merged into `windows-port`. Also review if T3 at 1:1 depth still merges with the penalty on: that would mean the two genomes were never separate polymers at the point where merges are scored, and the answer lies in the fine sweep, which this plan deliberately leaves alone.

## Package 4: raise the 45 Mb ceiling

Goal: T4 (*Chlamydomonas*, about 111 Mb) is recovered as one bin, and T5 does not produce a giant host bin.

The ceiling exists to stop unrelated marker-free DNA from snowballing into one bin. Xu's notes mention a 24.5 Mb bacterial "soup" that the sparse rule already lets through. So the ceiling is raised only where there is positive evidence that the bin is one eukaryote.

### Design

1. New parameter `max_genome_bp_euk_pos` (start at 80 Mb, then 150 Mb). It applies to a merge only when the union is eukaryote-positive with at least 20 eukaryote markers present and its eukaryote duplication fraction (above the ploidy allowance) is at most 0.10. In every other case the existing 45 Mb and 16 Mb ceilings apply unchanged.
2. Replace the literal `35.0e6` in `split_soup_round` with 0.78 times the ceiling in force for that bin, which is the same ratio as today. For eukaryote-positive bins with low duplication, the size-only trigger is then well above the genome sizes we can reach, and the duplication trigger from package 3 does the real work.
3. `bucket_solver.py` line 1675 uses the ceiling in force for the receiving bin.
4. Leave `fork_max_bp` (12 Mb) alone. Strain forking is a prokaryote feature.

Why a plant or animal host is held back: its BUSCO genes are fragmented at low coverage, so it rarely reaches 20 detected markers, and land plants carry many duplicated BUSCO genes, which fails the duplication condition. The host veto after binning remains the main defence; this only stops the solver from building the giant bin in the first place.

### Steps

1. Implement points 1 to 3 in Python and Rust, with `max_genome_bp_euk_pos` defaulting to 45 Mb so nothing changes until it is raised.
2. Run T4 and T5 at 45, 80 and 150 Mb. Record bin sizes, purity, peak memory and wall time at each.
3. Run T1, T2, T3 and T6 at the chosen value.
4. Run the hold-out T7 once, with every switch on.

Exit test: on T4 one bin holds at least 85% of the *Chlamydomonas* reference at purity of at least 97%. On T5 no bin over 45 Mb contains more than 5% plant sequence. T1 to T3 unchanged. Peak memory on T4 under 46 GB.

A practical limit to state plainly: with reads capped at 10 Gbp, a 150 Mb genome only reaches useful depth if the alga is most of the sample. The ceiling stops being the constraint somewhere near 100 Mb; depth becomes the constraint instead.

## Order, dependencies and review points

```
Package 0 (test kit) --> Package 1 (scanner) --> Package 2 (reattach) --> Package 3 (anti-merge) --> Package 4 (ceiling)
```

- Package 2A does not depend on the scanner at all and can run in parallel with package 1. Package 2B can be built in parallel using the current scanner; confirm its marker thresholds after package 1.
- Package 4's code is small, but its condition depends on the eukaryote-positive class from package 3.
- Review points: package 1 step 4 (diagnosis tables), package 2 exit (threshold margins), package 3 exit (core diff). The first two can be judged by Dan from a short summary. The third is the one to spend Fable on.

## What I could not check

- **The Windows port.** I planned against Xu's public commit. If the port has already changed `features.py`, the scanner's cutoff loading, or the bank arguments, some steps are partly done. The first action in each package should be to diff the named functions against Xu's commit.
- **BUSCO set names and sizes.** The plan assumes a universal `eukaryota` set of roughly 130 profiles (Xu's "euk255" name comes from the older release, which had 255) and at least one green-algae lineage set of over a thousand. The sets are already in `D:\Algae_Data`; read the counts from each set's `dataset.cfg`.
- **`miniprot` on native Windows.** Unverified, and only needed if the package 1 fallback is triggered.
- **Why the 0.7 Mb piece split.** Resolved in revision 1: the package 0 forensics showed it was depth under GC bias, not composition as I first read it.
- **How well the log-linear GC correction fits.** The bias curve in the *O. tauri* library has only been summarised to me as 108x falling to 11x. If it bends sharply, 2A will under-correct at the extremes and 2B's junction test carries the load.
- **How common such biased libraries are.** One sample is not a rate. Log the fitted slope for every sample from now on.
- **Runtime and memory of the larger tiers.** T4 has not been run in any form. Its numbers are the first real measurement of a 100 Mb genome on this machine.
