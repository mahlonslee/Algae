# Ryan Xu's agentic genome-discovery run: research dossier

Compiled 2026-12-11 as a protocol base for an algae search. Everything below was checked against primary sources unless marked otherwise.

## Sources and how far each was checked

| Source | Status |
|---|---|
| Xu's X article, "How an amateur biologist and a few agents discovered 200k species of bacteria in 2 weeks" (@small_LM, Dec 8 2026), https://x.com/small_LM/article/2130348094030045526 | Read in full |
| GitHub repo `ry-xu/mag-research` (single commit `e03c9bf`, Dec 8 2026), https://github.com/ry-xu/mag-research | Cloned; all 8 reports in `docs/`, the 3 tables in `data/`, and the eukaryote-relevant code read |
| Yahoo Finance video page, TLDR summary, Limitless podcast listing, vibeleaderboard summary | Read as secondary sources only |
| YouTube video `Jivghw9jhQU`, @SciTechera post, the MDPI paper Gemini cited | Not checked (could not be read from here) |
| Genome catalog (FASTA + metadata) | Not released yet. The repo says it is "being packaged for Hugging Face Datasets" (~220 GB) with no link as of the Dec 8 commit |

Important caveat that applies to everything: the repo's technical reports are labelled "AI-generated technical report (not line-edited by a human)". Nothing is peer reviewed. There is no preprint.

## 1. Headline numbers (verified)

- 61,896 public metagenomes processed (rounded to "62k"), about 560 to 586 Tbp of reads, over about 4.5 days (Dec 2 to Dec 6 2026).
- About $9,650 total cloud spend, about $0.14 per metagenome, on CPU-only GCP `c3d` Spot VMs. Compute sponsored by EquiLibre Technologies; Gemini and Claude tokens sponsored by Macrogrants; Jonathan Eisen advised.
- 6,605,244 candidate bins, 887,150 CheckM2 MQ bins, 321,893 already-known bins stripped before QC.
- Prokaryotes novel against five references at 95% ANI / 25% AF: 235,511 MQ / 177,774 strict / 100,925 HQ (225,219 bacteria + 10,292 archaea at MQ). Conservative floor after excluding 1,378 studies whose authors had published MAGs: 204,143 / 154,963 / 88,713.
- Giant viruses: 7,600 species (2,488 HQ).
- Microbial eukaryotes: 997 species, of which 179 are HQ. (997 is the total, not 997 plus 179.)

## 2. Agent setup and research process

What the article states:

- Models: "gemini/claude tokens". A separate tutoring chat called "bio prof" ran on "Gemini Neon". The solver package is named `opus_onephase`, which suggests Claude Opus wrote it, but that is my inference. The harness (Claude Code, etc.) is never named.
- One main agent drove the work, spawning subagents on request. Xu's actual prompts are quoted in the article:
  1. Benchmark existing methods on standard datasets with a train/test split, then improve on them.
  2. "spin up agents to reduce iteration time 100x. write faster versions of all existing software and from now on always have one agent constantly focused on reducing end to end iteration time."
  3. "spin up 10 subagents to test out orthogonal approaches from scratch with minimal priors... target not just bacteria/archaea but also things that traditional approaches are worse at like giant viruses, eukarya, plasmids".
  4. "spin up 10 subagents that go through samples where we lose the most mags and construct the mags by hand to mine for intuition/insight."
- Daily loop for about a week: agents iterate, then "manual MAG" agents do failure forensics, then Xu discusses the findings with "bio prof", then he passes a list of ideas to the main agent for the next day.
- The enabling idea is a "cheaply verifiable reward": a frozen truth-based scorer (`bench/score.py`, SHA-256 prefix `00b6c239`) on benchmarks with known answers.
- His own warnings: "More than half of my conversations with agents read like interrogations", agents overfit to new sample sets for hours, and they ignored the instruction to merge assembly and binning until prodded.
- The search infrastructure was "entirely agent implemented and run", built and tested in under two hours, and live-streamed on X.

Benchmarks used: CAMI II Airways, GI and Marine (single and 10-sample), CAMI II Strain Madness, ZymoBIOMICS D6331, wild monkey gut `SRR26073960` (PRJNA1017905), HMP2 human gut (PRJNA398089), woodchip bioreactor (PRJEB41770), plus dev tiers `mbarc26`, `tiny_4s`, `xk_S4` (a simulated cross-kingdom tier with eukaryotes and 5 organelles), `jin-ms8`, and a held-out `nondev_ncbi20_s2`. Only CAMI II Marine was used in development.

## 3. The pipeline

### 3.1 Core method (new code, in the repo)

| Component | What it does | Key parameters |
|---|---|---|
| `bm-graph` (Rust) | Streaming multi-k de Bruijn assembler with in-graph read counting. Replaces MEGAHIT + minimap2 + samtools | Error correction at k=19. Quality mode k = 21,31,49,73,95,119. Fleet mode `--fast --klist 31,59,89,119` on deep runs (produced about 80% of the catalog). Keeps all unitigs ≥ 200 bp. Read-touch depth via k=19 minimizer mapper |
| `bm-uemb` (Rust) | 64-dimensional per-unitig embeddings, CPU only | Removing them cost the most on plasmids and eukaryotic nuclear genomes in ablations |
| `opus_onephase` + `bm-onephase` (Python + Rust) | One joint solver assigns unitigs, with integer copy numbers, to genomes on the graph. Contigs are spelled out after binning | Energy = coverage flow + composition + open-end closure + single-copy-gene term. Depth-noise floor `sys_depth = 0.18`. 136 canonical tetranucleotides. `join_policy = spanned` (cross a repeat only if paired-end support is ≥ 2x the alternative) |
| `bm-scg-m4` (Rust) | Marker HMM scanner inside the solver | 60 bacterial + 26 archaeal HMMs |
| `bm-qc` (C++20) | Fast pre-filter deciding which bins go to official QC | Forwards 25.6% of bins; keeps 99.17% of MQ and 100% of HQ on a 3,038-bin calibration set |
| `bm-sketch` (Rust) | FracMinHash sketcher | |

The three things ablation says matter most: binning on the graph, keeping unitigs down to 200 bp, and the 18% depth-noise floor. The search ran in single-sample mode only, although the method is stronger multi-sample.

Known weaknesses the repo admits: lower N50 than MEGAHIT (median 15.5 kb vs 30.2 kb for GlobDB), more misjoins on some tiers, more GUNC failures from <1 kb unitigs (dropping them post hoc with `--min-contig-len 1000` fixed most), over-merging of close relatives in single-sample hot-spring data, and under-assembly at low coverage.

### 3.2 Speed-ups of existing tools (in `tools/speedups/`)

| Tool | Target | Category | CPU speed-up |
|---|---|---|---|
| `megahit_exact` | MEGAHIT 1.2.9 | bit-exact | 2.7x |
| `megahit_99` | MEGAHIT 1.2.9 | ~99% match | 6.6x |
| `hyper_multik` | assembler | free rewrite | 12.3x |
| `fastcov3` | minimap2 + samtools + JGI depth | ~99% match | 16.1x |
| `metabat2_fast` | MetaBAT2 | ~99% match | 14.7x |
| `sb2_native` | SemiBin2 | ~99% match | 21.9x |
| `skani_turbo` | skani vs GTDB | ~99% match | 25.7x |
| `checkm2_cascade99` | CheckM2 1.1.0 | ~99% match | 1.1 to 2.2x |
| `gunc_cascade99` | GUNC 1.1.1 | ~99% match | 1.1 to 1.9x |
| `bettercheck` | CheckM2 replacement | free rewrite | 65 to 1,500x |
| `bettergunc` | GUNC replacement | free rewrite | ~2,000x |

End to end, reads to MAGs is 7.0 to 9.7x faster than stock MEGAHIT + SemiBin2 for his own pipeline, and 11.7 to 13.9x for the accelerated standard tools. With stock CheckM2 and GUNC included the full stack is only 1.5 to 2.0x faster, because DIAMOND dominates. All published scores used unmodified CheckM2 1.1.0 and GUNC 1.1.1; the QC rewrites were never used for catalog numbers.

### 3.3 Production worker flow

1. Routing to three Spot VM tiers by input size: 0.65 to 9.5 Gbp (28 GB RAM per slot), 9.5 to 18 Gbp (92 to 95 GB), 18 to 250 Gbp (185 GB).
2. Reads pulled as `.sra` from AWS Open Data bucket `sra-pub-run-odp` ($0 egress) and streamed with `fasterq-dump --stdout` straight into `bm-graph` (no scratch disk).
3. `bm-qc` pre-filter.
4. Known-species pre-strip with `skani` against GTDB, SPIRE and the growing own catalog.
5. Confirmation by kingdom:
   - Bacteria and archaea: Pyrodigal gene calls under genetic codes 11, 4, 25, 15, then CheckM2 1.1.0, then GUNC 1.1.1.
   - Giant viruses: ≥ 3 of 5 core NCLDV hallmarks and ≥ 5 GVOGs, Tiara + Barrnap host-contig stripping, CheckV 1.5, ≥ 100 kbp.
   - Microbial eukaryotes: Tiara, compleasm with `eukaryota_odb12`, two-stage animal/plant host-DNA veto.
6. Central dedup: 8-shard `skani` server against GTDB R232 (199,923 species) and SPIRE v1 at < 95% ANI with ≥ 25% AF, self-dedup at 95% ANI / 20% AF.

Other external tools: skani 0.4.0, DIAMOND, Pyrodigal, sra-tools, minimap2, GTDB-Tk 2.8.0, IQ-TREE3, FastTree2.

### 3.4 Quality tiers and novelty

- MQ: CheckM2 completeness ≥ 50%, contamination ≤ 10%, GUNC pass.
- Strict: completeness − 5 × contamination > 50, GUNC pass.
- HQ: completeness ≥ 90%, contamination < 5%, GUNC pass. rRNA and tRNA are not required, so this is not full MIMAG HQ.
- Novel: < 95% ANI at ≥ 25% AF against GTDB R232, SPIRE v1, China GWH, GlobDB R232, and 430,670 public MAGs released after September 2025.

## 4. Dataset search

### 4.1 Pre-assembly filters (no compute spent)

Start: 254,634 non-human environmental SRA runs. Human clinical, lab mouse, livestock and food samples were excluded up front.

1. Logan (public k-mer unitigs): skipped 52,815 runs with almost no sequence ≥ 2 kb.
2. NCBI SRA STAT k-mer taxonomy: skipped 4,536 runs with ≥ 50% animal + land-plant reads or ≥ 15% human reads. Chlorophyta were explicitly exempt "to keep microbial eukaryotes".
3. skani near-clone filter: skipped 5,670 runs ≥ 95% ANI to a queued sibling in the same BioProject.

### 4.2 Adaptive queue (from run 34,526)

Hourly reranker ranking runs by expected new species per dollar: a Poisson GBDT on Logan stats, depth, platform, biome and 25 STAT features; empirical-Bayes posteriors per BioProject and per ~25 km grid cell; a rediscovery discount (68% of rediscoveries came from the same BioProject, another 12% from within 1 km). Kingdom weights: giant viruses 2.5x, microbial eukaryotes 4.0x, with the eukaryote bonus vetoed in host-associated biomes.

### 4.3 Phases

| Phase | Runs | Mean input | Cost per run | What changed |
|---|---|---|---|---|
| 1 | 34,525 | 3.86 Gbp | $0.071 | Shallow runs, 6-k assembly |
| 2 | 16,341 | 16.4 Gbp | $0.289 | Depth tiers, 4-k fast mode, reranker |
| 3 | 11,030 | 17.4 Gbp | $0.153 | Dense packing, 16 Gbp read cap (raised to 48 Gbp for extreme habitats), wild-animal guts, late probes |

### 4.4 Late discoveries about where to look

- Wild-animal guts had been excluded entirely by the agents. Eisen caught this on a call. Probes then gave 71 to 142 species per dollar against an average of about 25.
- The 16 Gbp read cap hurt deep environmental samples; reading 40 Gbp instead gave 2.3 to 3.7x more novel species on the top targets.
- "Host genome" uploads (`library_source = GENOMIC`): a DIAMOND read-sampling assay on 240 runs rejected about 200 host-dominated libraries (corals, tunicates, cloned mosses) and found wild marine sponges up to 80% prokaryotic and wild Sphagnum mosses 37 to 76% prokaryotic.
- Sandpiper (QUT), a SingleM marker-gene index over 913k SRA runs, predicted high-yield runs far better than their own ranker (AUC 0.96 to 0.975). Found too late to use much.

### 4.5 Yields by sample type (strict species per dollar, depth-weighted)

Best: Neotoma woodrats 142, fossorial rodents 130, musk deer 124, anteaters and armadillos 99, voles 96, pikas 77, wild elephants 71, deep groundwater 60, caves 55, hot springs 55, microbial mats 40, vents and seeps 33. Controls: bulk soil 21, bird and fish guts 19, freshwater pelagic 16, marine pelagic 9.

### 4.6 Accessions actually named

The per-genome accession table is part of the unreleased catalog. What is public now:

- Top-yield BioProjects per niche (from `data/niche_hotspots_verified.csv`): PRJNA858913 (groundwater), PRJNA942254 (sloth/xenarthran gut), PRJNA1158499 (wild primate), PRJNA1091216 (wild rodent), PRJEB76898 and PRJNA1198096 (reptile), PRJDB31830 (wild ruminant), PRJNA890321 and PRJNA1029302 (bird/fish), PRJNA1219247 and PRJNA1244896 (vents), PRJEB67757 (hot springs), PRJDB35180 and PRJNA689927 (caves), PRJNA1357845 (microbial mats), PRJNA1081324 (soda lakes), PRJNA450643 and PRJNA886482 (marine pelagic), PRJEB29238 and PRJEB85861 (freshwater pelagic), PRJDB38668 (soil).
- Candidate deep lineages: SRR30322410 (candidate phylum, sister to Cyanobacteriota), SRR35204273, SRR30322404, SRR30322384, SRR12274748, SRR30015101, SRR6670123, SRR22534032, SRR35927041, SRR29761459.
- Wild test runs: SRR26073960 (monkey gut), SRR35816490 (Yellowstone), DRR596237 (Hakuba hot spring).
- PRJNA1370125: a mislabelled desert-spring study with 374 registered MAG BioSamples that triggered the anti-scooping rule.

## 5. The eukaryotic track in detail

This is the thinnest part of the public record. What exists:

- Target set by Xu's prompt: "giant viruses, eukarya, plasmids".
- In the solver (`python/opus_onephase/engine.py`, `replicon_filter.py`): a bin is treated as a "sparse-SCG eukaryote" when it is large but has few prokaryotic markers (> 5 Mb with < 38 bacterial and < 15 archaeal markers, or > 3 Mb with < 20 and < 11). Such bins are exempt from the prokaryotic marker penalty and get a 45 Mb genome-size ceiling instead of 16 Mb. A diploid detector (1:1 bubble-arm ratio, ≥ 200 bubbles, ≥ 2 Mb haploid size, ≤ 6 markers per Mb) stops heterozygous eukaryotes being discarded as strain mixtures and rejoins their halves.
- In the pre-filter (`crates/bm-qc`): an intron-tolerant multi-exon chainer against `eukaryota_odb12.2` and `fungi_odb12.2` (gap ≤ 5,000 bp), plus an 18S/28S detector. Pre-filter tiers are MQ at ≥ 50% completeness without chimera flags and HQ at ≥ 90% plus an 18S or 28S hit. It was validated only on three fungi (S. cerevisiae, C. albicans, C. neoformans). No alga was tested.
- Confirmation: Tiara domain classification, compleasm with `eukaryota_odb12`, two-stage animal/plant host-DNA veto.
- Dedup: internal only, at 95% ANI / 20% AF, plus commit-time screening against "initial viral/EukProt/RefSeq reference sets". The repo says it was not deduplicated against TOPAZ or the Tara SMAGs, and that skani ANI is only approximate for eukaryotes.
- One anecdote: a prototype recovered a 38.0 Mb nuclear eukaryote with 0% BUSCO duplication from a shallow wild sample.

What is not published: the exact compleasm thresholds behind the final 997 / 179 counts, what the two "stages" of the host veto are, any taxonomic breakdown of the 997, any organelle (plastid or mitochondrial) separation step, any eukaryote-specific cost figure, and the genomes themselves.

## 6. Verdict on each Gemini claim

| Gemini claim | Verdict |
|---|---|
| Agents wrote and ran pipelines instead of reading DNA | Supported |
| Dedicated eukaryotic track yielding 997 MQ and 179 HQ | Supported, with the correction that 179 is a subset of 997 |
| That category "includes microalgae" | Unverified. No taxonomy of the 997 is published. The only algae signal is the Chlorophyta exemption in the host filter |
| Unified assembly-and-binning algorithm | Supported |
| Legacy tools rewritten from scratch, > 10x faster on CPUs | Partly. Speed-ups range from 2.7x to 25.7x for the tools that preserve output, and only 1.5 to 2x end to end once stock CheckM2 and GUNC are included. The from-scratch QC rewrites were not used for results |
| 62,000 metagenomes queried | Supported (61,896) |
| Agents "automatically" identified wild animal guts as high-yield | Misleading. The agents had excluded all animal guts; Jonathan Eisen prompted the probe |
| Sponges, moss, and microbes in mislabelled "host genomes" | Supported |
| QC with CheckM, GUNC and skani at < 95% identity | Supported, but it is CheckM2 1.1.0, not CheckM, and the rule is 95% ANI at ≥ 25% aligned fraction against five references |
| ~230,000 bacterial genomes for under $10,000 | Supported (235,511 MQ prokaryotes including 10,292 archaea; ~$9,650). These are candidate species, not validated ones |
| Bacterial binners group by "codon usage and coverage" | Wrong. They use tetranucleotide frequency and coverage |
| MetaEuk and EukRep as "eukaryotic binners" Xu would optimise | Not from Xu, and mislabelled. MetaEuk is a gene predictor and EukRep a contig classifier. Xu used Tiara and compleasm |
| compleasm or BUSCO markers plus host decontamination | Supported for compleasm (`eukaryota_odb12`) and a host veto |
| GTDB holds ~200,000 species | Supported (199,923 in R232) |
| Anchoring with 18S and rbcL | Gemini's own suggestion. Xu's code detects 18S/28S only as a quality gate; rbcL appears nowhere |
| Algal genomes cost more compute per species | Gemini's reasoning, not a finding. Xu publishes no per-eukaryote cost, and his solver caps eukaryote bins at 45 Mb |
| "Four and a half days", "10 agents" (press) | 4.5 days is the search only; the whole project took about two weeks. "10" is the number of subagents in two of his prompts |

## 7. What this means for an algae search

Reusable as is:
- The zero-compute triage stack: Logan for assemblability, STAT for taxonomic content, same-BioProject near-clone skipping, and streaming from `sra-pub-run-odp`.
- STAT profiles can be turned around to select for runs rich in algal reads rather than to filter host reads.
- The DIAMOND read-sampling assay on `library_source = GENOMIC` uploads, which is where symbiont and contaminant algae would hide.
- The agent workflow: a frozen truth scorer, a standing speed-up agent, failure-forensics subagents, and sceptical review.
- `bm-graph` and the solver, which already carry eukaryote and diploid guards.

Needs changing for algae:
- His queue was tuned for prokaryote novelty, so the habitats richest in algae (marine and freshwater pelagic) were his lowest-ranked. The yield table cannot be reused; an algae-specific prior is needed.
- The 45 Mb ceiling excludes most algae beyond the small picoeukaryotes (Ostreococcus and Micromonas fit; Chlamydomonas at ~110 Mb and most diatoms do not).
- The 16 Gbp read cap and single-sample mode both work against large, low-abundance genomes. Co-assembly or multi-sample mode is the obvious lever.
- `eukaryota_odb12` is generic. Lineage sets such as chlorophyta or stramenopiles would give truer completeness.
- There is no plastid or mitochondrial handling, no eukaryote contamination check equivalent to GUNC, and novelty was not checked against TOPAZ, Tara SMAGs or other algal references.
- Sandpiper is built on SingleM, which I believe profiles bacteria and archaea, so it likely will not rank runs by algal content. Worth confirming.

Open follow-up: when the Hugging Face catalog appears, the eukaryote metadata (source run, biome, genome size, compleasm score) will show which of the 997 are algae and which BioProjects they came from. That is the single most useful missing input.
