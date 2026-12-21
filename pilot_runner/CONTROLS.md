# First pilot run: control-run checklist

Batch 4a runs the four positive controls (shortlist slice E) before anything else. Each is a culture or near-monoculture of a known alga with a reference genome, so the right answer is known in advance. If the workflow recovers all of them, the other 107 runs can start. If it does not, the failure points at a setup problem, not at the samples.

The report judges the controls automatically. Run it, read the verdict, and use this page for what each check means and what to do when one fails.

```
python -m pilot_runner controls --config pilot.toml          # verdict, plus every check that did not pass
python -m pilot_runner controls --config pilot.toml --all    # every check
```

Exit code 0 means pass (warnings allowed), 1 means a control failed, 3 means no control has finished yet, and 5 means none was selected. The same verdict is at the top of `pilot_report.html`, and every check is a row of `controls_check.tsv` next to it. Both are refreshed after every job.

## 1. Before the run: smoke checks

Tick these in order. All of them run on the PC in a normal Command Prompt.

- [ ] **The runner's tests pass.** `cd pilot_runner`, `set PYTHONPATH=src`, then `python -m pytest`. All tests pass, in about 30 seconds.
- [ ] **The dry run passes.** `python pilot_runner/dryrun/dryrun.py "C:\LLM Projects\Algae_ID dryrun" --bio-bin C:\bio\bin`. About five minutes. It runs real sra-tools, DIAMOND, euk_qc and algae_markers on small data, with stand-ins for the assembler and solver.
- [ ] **`check` reports no problems.** `python -m pilot_runner check --config pilot.toml` lists every tool, the Python packages, free space and network. Exit code 0.
- [ ] **Completeness is measured.** `check` shows `marker scanner bm-scg:` with a path, a `marker set ...` line for each lineage folder in `[commands] markers`, and `pyhmmer: ok`. Without the markers command every bin is `unscored` and every control fails its tier and completeness checks.
- [ ] **`plan` shows the right four jobs.** `python -m pilot_runner plan --config pilot.toml --slice E` lists the four controls in rank order (SRR37784535, ERR13834996, SRR7526649, ERR10493237) with their download mode, and prints the exact commands for the first one. ERR10493237 is single-end: the runner marks it skipped when it reaches it, unless you enable it (below).
- [ ] **The solver command uses the algae profile.** `[commands] bin` has `--no-uemb --algae` plus `--set euk_markers=true --set euk_busco_dirs=...` (without `euk_busco_dirs`, `--algae` refuses to start), and the `windows-port` build has the raised eukaryote ceiling in `--algae` (package 4: 150 or 200 Mb for marker-confirmed eukaryotes). Without it *Chlamydomonas* splits into pieces and fails (see below).
- [ ] **Placement uses the calibrated cut-offs.** Either the reference sets in `[place] refs` were built with the current algae_markers (the calibrated values are its defaults), or `[report] novelty_thresholds` points at `marker_placement\calibration\thresholds.json`. The "Novelty cut-offs used" table at the end of the report shows which. With the old provisional cut-offs a known alga can still pass, but the novelty checks then test the wrong rules.
- [ ] **The marker references hold all four genera.** They are built from the full PR2 release, not the small test extract.
- [ ] **Decide on the fourth control.** ERR10493237 (*Chlorella*) is the only single-end run in the shortlist and is skipped by default. To include it, set `[run] skip_single_end = false` and fill in `[commands] assemble_single`. Otherwise the verdict counts three controls and says so.
- [ ] **Windows is ready for a long run.** Defender exclusions for the scratch, data and database folders; Windows Update paused, or `autostart` set up.

## 2. During the first job: things never tested on real data

The assembler (`bm-graph`) and the solver were stand-ins in every test so far. Their real settings have only been run on simulated reads. Watch the first control (SRR37784535, *Phaeodactylum*, about 260x) closely:

- [ ] **Assembly starts.** `logs\SRR37784535\assemble.log` shows `bm-graph` accepting its arguments (`--max-bases`, `--max-ram-gb`, `--threads`) and the existing empty `--out` folder. A failure in the first minute is an argument-name problem: fix `[commands] assemble` and run again.
- [ ] **Assembly memory stays under 46 GB.** Task Manager, or `assemble_peak_ram_gb` in `pilot_summary.tsv` when the step ends. This is the first measured figure for plan section 7 risk 2.
- [ ] **Binning writes `kept_bins\`.** The bin step fails with a clear message if the folder name differs. Check `bin.log` for the `--algae` profile line.
- [ ] **QC and placement find tools and databases.** If three jobs in a row fail at the same step the runner stops (exit code 4); that is a path problem in `pilot.toml`, not bad data.
- [ ] **Downloads behave.** The first job is prefetched. A streamed job uses `fastq-dump -X`, which takes the first N spots, not a random sample.

## 3. Expected results

The report finds, in each control's results, the best bin named as the expected genus (not rejected; a bin named as the genus by its 18S or plastid marker comes before one whose 18S only stops at the expected class, then best tier, then completeness. For *Nannochloropsis*, whose 18S is expected to stop at the class, the two count the same: best tier, then completeness, and only then the bin named as the genus) and checks it against the values below. **Target** passes; between target and **fail line** warns; past the fail line fails.

| | *Phaeodactylum tricornutum* | *Nannochloropsis* | *Chlamydomonas reinhardtii* | *Chlorella variabilis* |
|---|---|---|---|---|
| Run | SRR37784535, about 260x | ERR13834996, about 130x | SRR7526649, about 75x | ERR10493237, about 60x, single-end |
| Sample | Phycosphere sample dominated by the alga (labelled metagenome) | Aquaculture tank, *N. gaditana* or *N. oceanica* | Culture | Culture, 58% bacterial reads |
| Reference genome | CCAP 1055/1: 27.4 Mb | *N. gaditana* about 29 Mb; *N. oceanica* about 29 to 31 Mb, about 30 chromosomes | CC-503 v5 / CC-4532 v6: about 111 to 114 Mb, 64% GC | NC64A: 46.2 Mb, 67% GC |
| QC tier | HQ (MQ warns) | HQ (MQ warns) | HQ (MQ warns) | HQ (MQ warns) |
| Completeness, % | target 85, fail below 60 | target 90, fail below 70 | target 90, fail below 70 | target 90, fail below 70 |
| Contamination (raw marker duplication, the tier's measure since 18 Dec 2026), % | target 5, fail above 10 | target 5, fail above 10 | target 5, fail above 10 | target 5, fail above 10 |
| Nuclear size, Mb | target 22 to 32, fail outside 16 to 40 | target 24 to 36, fail outside 18 to 42 | target 95 to 125, fail outside 70 to 150 | target 38 to 52, fail outside 30 to 60 |
| 18S name | *Phaeodactylum* | *Nannochloropsis* or *Microchloropsis*; stopping at Eustigmatophyceae also passes | *Chlamydomonas* | *Chlorella* |
| 18S novelty call | known species (new species warns, deeper fails) | known species | known species | known species |
| Plastid marker name (advisory) | *Phaeodactylum* | *Nannochloropsis* | *Chlamydomonas* | *Chlorella* |
| Plastid, kb (advisory, ±15%) | 117.4 | about 117 | about 205 | about 125 |
| Mitochondrion, kb (advisory, ±25%) | 77.4 (41.9 with its 35.5 kb repeat region collapsed) | about 40 | 15.8, linear | about 78 |

Checks on every control:

| Check | Pass | Warn | Fail |
|---|---|---|---|
| Job finished | done | | failed at any step |
| Peak RAM | under `[run] max_ram_gb` (+5%) | over it | |
| Expected genus recovered | a bin named as the genus | | none, or only rejected bins |
| Called an alga | | | the bin is called host or non-algal |
| QC tier | HQ | MQ | LQ or lower |
| Completeness, contamination, nuclear size | inside target | inside tolerance | outside tolerance |
| 18S names the genus | genus or synonym | name stops above genus, at the class or above it (except *Nannochloropsis*, where stopping at the class passes), or no 18S | another genus |
| 18S novelty call | known species | new species, or no call | new genus or deeper |
| Not a novelty candidate | | | the bin is a novelty candidate |
| Plastid marker, plastid novelty | genus, known species | anything else (advisory only) | |
| Plastid recovered | in the bin plus what the organelle track paired with it, within ±15%; or else an unpaired circle named as the genus (within ±15% when its length is known; with several, the one closest to the reference length) | missing or the wrong size | |
| Mitochondrion recovered | in the bin plus what the organelle track paired with it, within ±25% | missing or the wrong size | |
| Other novelty candidates in the sample | listed for a look (INFO), never a failure | | |

euk_qc's HQ needs nuclear rRNA on a kept contig or linked to the bin, found by the `rrna` and `rrna_links` commands (`euk_qc scan-rrna` and `link-rrna`, or barrnap): an 18S or 28S by default (a 5.8S alone is not enough), or 18S, 28S and 5.8S with `hq_rrna_rule = "all"` (the GSC MIMAG checklist's eukaryote rule, held for decision). A bin that meets the HQ marker targets without it is MQ, with the reason "HQ markers, but no nuclear 18S/28S found in the bin …" (default rule) or "HQ markers, but nuclear rRNA missing: …" (with the missing types, rule "all"). When that is its only reason, an 18S would complete the rule, and placement found an 18S on a contig euk_qc kept as nuclear (in its `<bin>.nuclear.fa`; a partial 18S counts), the report grades it HQ and adds the reason "HQ: nuclear 18S found at placement". An 18S on a contig euk_qc removed does not count, and without `<bin>.nuclear.fa` the bin stays MQ. The QC tier check uses the report's tier; euk_qc's own tier is in the `qc_tier` column.

A control is **FAIL** if any check fails, **WARN** if any warns, **PASS** otherwise, and **NOT_RUN** until its job finishes. The batch is FAIL if any control failed, otherwise PASS (with warnings, if any), counting only the controls that finished. A failed job is a failed control.

The values are in `src/pilot_runner/controls.py`. To change one without editing code, put a JSON file in `[report] controls_file`, keyed by accession with the same fields, for example `{"SRR37784535": {"completeness": {"pass": 80, "warn": 60}}}`. Only the fields given are replaced.

### Why these numbers

- **Earlier results.** Earlier checks in this project recovered *Ostreococcus tauri* matching its published genome at 99.7% with both organelles, and *Nannochloropsis* matching all 30 chromosomes. The solver tests with the algae changes gave *Chlamydomonas* as one 101 Mb bin at 98.3% complete and 100% pure (T4), and *Ostreococcus* at 98.8% (T1). Real reads from real cultures will do somewhat worse, so the targets are 90% completeness and 5% contamination (euk_qc's HQ line), with the fail line at 70%.
- ***Phaeodactylum* is a diatom.** The diploid diatom solver test (T7) reached only 79.6% completeness, so its target is 85% with the fail line at 60%. Plastid 16S barely separates diatom ranks, so its plastid naming is advisory.
- ***Chlamydomonas* needs the 150 Mb cap.** Under Xu's original 45 Mb cap its best bin held only 45.9% of the genome. A *Chlamydomonas* control that fails with a bin of about 45 Mb means the `--algae` profile, or the build with the raised cap, is not in use.
- **Genome sizes** come from the reference assemblies. The ranges allow for repeats the assembler collapses (smaller) and for leftover bacterial or organelle contigs (larger).
- ***Phaeodactylum* is diploid.** Heterozygous regions can assemble twice, so a contamination or size warning on this control alone may be ploidy rather than contamination. Check `needs_review` and euk_qc's haplotig-like duplication before treating it as a problem.
- **Nannochloropsis has two genus names.** *N. gaditana* is now *Microchloropsis gaditana*, and the two genera's 18S are identical, so the 18S name may stop above genus (the report sees it at class level, Eustigmatophyceae). The report accepts both genera, and the plastid 16S names the species. The aquaculture tank may hold *N. oceanica* rather than *N. gaditana*; only the genus is checked.
- **Organelle sizes** are the published plastid and mitochondrial genomes (*N. gaditana* strains vary, 115 to 118 kb and 38 to 42 kb). The plastid often comes out as its own closed circle rather than in the nuclear bin, and the mitochondrion as a small bin of its own; the organelle track (`qc\organelles\`) pairs these with the nuclear bin and their length counts. An unpaired circle named as the genus also passes for the plastid. These checks only warn. The *Phaeodactylum* mitochondrion is 77.4 kb, but 35.5 kb of it is one large repeat region (Oudot-Le Secq and Green 2011), which short reads collapse, so its range starts at 75% of the 41.9 kb left when the repeat counts once.

### What the novelty check does and does not test

A known alga must come out as a known species. If it comes out as a new species or deeper, either the references lack it or the cut-offs are wrong for its group, and every novelty claim in that group is then suspect.

The controls test only the easy direction. They cannot test whether a real new genus is called new genus, because every control's own species is in the references. The calibration shows the hard direction is less reliable: with its genus hidden, *Ostreococcus tauri* is 95.7% to the nearest Mamiellales and the calibrated 18S cut-offs call it a **new order** candidate, when the right answer is **new genus** (*Bathycoccus* is still present, and the tree places it next to *Bathycoccus*). About 4% of 18S calls come out two or more steps too novel like this. So treat any rank deeper than new genus from the 18S alone as a candidate to check against the tree and the plastid marker, not as a result.

## 4. When a check fails

| What failed | Most likely cause | What to do |
|---|---|---|
| Job finished (failed at `fetch`) | Network, or sra-tools paths | Read the error in `pilot_summary.tsv` and `logs\<job>\fetch.log`; `run --retry-failed` |
| Job finished (failed at `assemble` or `bin`) | Real assembler or solver arguments differ from the config | Read the first lines of the step's log; fix `[commands]`; `run --retry-failed` |
| Peak RAM over the limit | 10 Gbp cap too high for this machine | Lower `[run] cap_gbp` to 6 to 8 (plan section 7 risk 2) |
| Expected genus not recovered | The genome was split, merged with another, or rejected in QC; or placement could not name it | Look at the job's rows in `pilot_bins.tsv`: if the genus is there but rejected, read `reasons`; if no 18S was found, check `[place] refs` |
| QC tier or completeness low, nuclear size small | Genome split across bins (the cap) or low coverage | *Chlamydomonas*: confirm `--algae` and the 150 Mb cap. Others: check the bin count and sizes in `kept_bins` |
| Contamination high, nuclear size large | Two organisms in one bin, or bacteria left in | Check `removed_pct` and `needs_review` for the bin |
| 18S names another genus | Wrong reference set, or a second alga dominates | Check `nuclear_best_ref` in `pilot_bins.tsv` |
| 18S novelty call new genus or deeper, or a novelty candidate | References without that genus, or old cut-offs | Check the cut-offs table in the report and that `[place] refs` was built from the full PR2 |
| Plastid or mitochondrion missing (warning) | Organelle reads filtered, or the organelle left in another bin | Look at `qc\organelles\organelles.tsv`: the organelle may be there but unpaired (see `pair_basis`), or untyped because `organelle_subjects` is not set; not a reason to stop the pilot |

After a fix, `python -m pilot_runner reset --config pilot.toml <run> --from <step>` and run again; `controls` then reads the new results.

## 5. Go or no-go

- [ ] `controls` exits 0: every finished control passes, possibly with warnings.
- [ ] At least three controls finished (all four if the single-end run was enabled).
- [ ] Each warning has been read and explained (for example: MQ instead of HQ, an organelle not found).
- [ ] Peak RAM and hours per job are noted for the estimate of the full run.

Then run the rest: `python -m pilot_runner run --config pilot.toml`.
