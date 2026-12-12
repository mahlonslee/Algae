# Marker profiles and tool tuning for algae: review before the first real run

Written 2026-12-11. Based on reading Xu's code at commit `e03c9bf` (`python/opus_onephase/features.py`, `_compat.py`, `engine.py`, `crates/bm-scg-m4/src/hmm.rs` and `main.rs`). Items marked "to confirm" are from my general knowledge and were not verified online today.

## 1. What Pfam and TIGRFAM actually do in Xu's solver

- The solver does not use all of Pfam or TIGRFAM. It uses 86 profiles: 60 bacterial and 26 archaeal single-copy marker genes, which are half of the standard GTDB `bac120` and `ar53` sets. The other half is deliberately held back for scoring, so the solver is never judged on the markers it optimised.
- They are scanned on prokaryote-style open reading frames under genetic codes 11, 4, 25 and 15, with a fixed cut-off of 60 bits.
- Their job is to tell the solver "this bin has two copies of a gene that should occur once, so it is two genomes" and "this bin is missing most single-copy genes, so it is incomplete".
- For eukaryotes this signal is switched off. A bin is treated as eukaryotic when it is large and has few of these markers, and from then on nothing checks whether it is one genome or several.

## 2. Verdict for an algae project

**Keep them, but they are not the algal signal.** They are bacterial and archaeal genes, so they say nothing useful about an algal nuclear genome. They still earn their place for three reasons:

1. Algal samples are full of bacteria. Binning those bacteria well is what pulls them cleanly away from the alga.
2. They are cheap: 86 small profiles, a few MB, seconds to scan.
3. The solver will not run without them as written.

**One hazard specific to algae.** Plastids descend from cyanobacteria and mitochondria from alphaproteobacteria, so organelle genes (ribosomal proteins, RNA polymerase subunits, elongation factors) hit these bacterial markers. Unhandled, a plastid genome looks to the solver like a fragment of a bacterium, and an algal bin holding its plastid looks contaminated. This needs the organelle handling in section 4.

**Availability (to confirm at download time).** Pfam is maintained by EMBL-EBI through InterPro and individual profiles can be fetched by accession. TIGRFAM development ended at release 15.0; the profiles are now hosted by NCBI and continued within NCBIfam. Only the 86 named accessions are needed, not the full databases. The GTDB-Tk reference package also contains them but is over 100 GB, so it is the wrong source.

## 3. What to add

The scanner already has the hooks. `bm-scg-m4` defines bank types beyond bacteria and archaea, including `euk` (BUSCO profile folders with their own score cut-offs, scanned with an intron-aware exon-chaining method that handles GT-AG and GC-AG splice sites) and `organelle`. The solver simply never passes them. So the additions below are mostly wiring, not new algorithms.

| Addition | Purpose | Where it plugs in | Windows |
|---|---|---|---|
| BUSCO `eukaryota` profile set | Positive evidence that a bin is eukaryotic, and a single-copy signal for eukaryote bins | `euk` bank of the scanner, inside the solver | Yes, data only |
| BUSCO algal lineage sets (green algae, stramenopiles and others; exact odb12 names to confirm, `trebouxiophyceae_odb12` exists) | Final completeness and duplication score per bin | After binning only, not inside the solver | Yes, data only |
| Organelle gene profiles: plastid (rbcL, psbA, psaA, psaB, atpA, atpB) and mitochondrial (cox1, cob, nad genes). These families are in Pfam | Label plastid and mitochondrial contigs, stop them being read as bacteria | `organelle` bank of the scanner | Yes, data only |
| Tiara | Independent contig labels: eukaryote, bacteria, plastid, mitochondrion | After assembly | Python, to confirm |
| PR2 (18S) and an rbcL reference set | Name the alga and test novelty against the largest algal reference collections | BLAST+ after binning | Yes |
| Protein references rich in algae: EukProt, MarFERReT (marine microbial eukaryotes), PhycoCosm proteomes | Per-contig taxon votes, contamination and host removal | DIAMOND after binning | Yes |

**Keep Xu's hold-out discipline.** Use the small universal `eukaryota` set inside the solver and score with the lineage sets and DIAMOND afterwards. If the same markers both guide the binning and grade it, completeness looks better than it is.

**Why the universal set in the loop, not the big lineage sets.** Lineage sets run to a thousand or more profiles and the intron-aware scan is the slowest kind. The universal set is roughly a hundred to a few hundred profiles (Xu's code refers to both a 255-profile and a 125-profile version), which keeps the scan fast and works before we know what lineage a bin is.

## 4. Tuning the tools for algae instead of bacteria

In rough order of expected benefit. Each is tested on the simulated algal benchmark before it is kept.

1. **Pass the `euk` and `organelle` banks to the scanner** (`features.py`, the `--bank` arguments). Today only bacterial and archaeal banks are passed.
2. **Identify eukaryote bins by BUSCO hits, not by missing bacterial markers** (`engine.py`, `is_euk_sparse`). This also fixes small picoalgae near 12 to 20 Mb, which the size rule handles poorly.
3. **Turn the single-copy penalty on for eukaryote bins using the BUSCO markers** (`engine.py`, where the term is zeroed for eukaryotes). This is the main defence against two algae being merged into one bin.
4. **Exempt organelle-labelled contigs from the bacterial marker penalty, and bin them separately.** They sit at 10 to 1,000 times nuclear depth, so depth-based binning will never place them with their nucleus. Pair them afterwards by co-occurrence.
5. **Raise the eukaryote genome ceiling** from 45 Mb to 150 Mb (`max_genome_bp_euk`).
6. **Use the unitig embeddings.** Xu's own ablation shows removing them hurt eukaryotic nuclear genomes most. `bm-uemb` built on Windows, so run without `--no-uemb`.
7. **Keep the diploid guard and test it on a diatom.** It already exists and matters more for algae than for bacteria.
8. **Check the intron settings against algal genes.** The chaining was validated on fungi. Test on an intron-dense green alga (Chlamydomonas), a compact one (Ostreococcus) and a diatom, and widen the allowed gap if genes are missed.
9. **Skip the alternative prokaryote genetic codes when scanning eukaryote contigs.** Minor speed gain.
10. **Raise scanner threads** from the default of 6 (`BM_SCG_THREADS`) and pin the scan to the CPU cores without direct memory, since it is not memory-bound.
11. **Leave the assembler alone for now.** Use the 6-k quality mode and change nothing in `bm-graph` until a real sample shows a specific problem, such as collapsed repeats or bubbles from heterozygosity.

A by-product worth keeping: the bacteria living with the algae get binned too. They cannot be scored with the standard tools on Windows, but they can be saved for later.

## 5. What this changes in the next step

Download list for the first real run, all small, sizes to be confirmed before fetching:

1. The 86 Pfam and TIGRFAM marker profiles (needed to run at all).
2. The BUSCO `eukaryota` set and two or three algal lineage sets.
3. The organelle gene profiles from Pfam.
4. One small public metagenome containing a known alga.

The heavier references (PR2, protein databases) can wait until the first bins exist.
