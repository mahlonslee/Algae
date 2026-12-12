# Adapting Xu's pipeline and search to microalgae and algae

Written 2026-12-11. Companion to [ryan-xu-pipeline-dossier.md](ryan-xu-pipeline-dossier.md). Code references are to `ry-xu/mag-research` at commit `e03c9bf`.

## Short answer

Yes, it is feasible, with two honest limits.

1. Only about half of what Xu ran is public. The assembler, solver, pre-filter and tool speed-ups are in the repo under MIT (three speed-ups are GPL-3.0 and one BSD). The cloud fleet, the queue ranker, the pre-assembly filters, the Tiara/compleasm wrapper and the host-DNA veto are not in the repo and have to be rebuilt from the descriptions in his reports.
2. Short-read metagenomes will give good genomes for small algae (roughly up to 100 Mb) and fragmentary ones for large algae. Lifting the size cap is a code change; getting enough sequencing depth on a 500 Mb dinoflagellate or seaweed genome is not. For macroalgae, the realistic product from metagenomes is plastid and mitochondrial genomes plus marker-gene detections, not nuclear genomes.

A pilot costs a few hundred dollars of cloud compute. A full campaign is probably $5,000 to $15,000. Both figures are my estimates, explained in section 5.

## 1. What can be forked and what must be rebuilt

| Piece | In the repo? | Plan |
|---|---|---|
| `crates/bm-graph` (assembler, read counting) | Yes | Fork, use mostly unchanged. Use multi-sample mode |
| `python/opus_onephase` + `crates/bm-onephase` (solver) | Yes | Fork and modify (section 3.1) |
| `crates/bm-scg-m4` (marker scanner, has an organelle HMM bank type) | Yes | Fork, add algal marker banks |
| `crates/bm-qc` (pre-filter, eukaryote BUSCO chainer, 18S/28S detector) | Code yes, model weights no | Fork, rebuild banks with algal lineage sets, recalibrate |
| `crates/bm-uemb` (embeddings) | Yes | Use unchanged at first |
| `tools/speedups/skani_turbo`, `fastcov3`, `megahit_99` | Yes | Use unchanged where needed |
| CheckM2 and GUNC speed-ups | Yes | Not needed. They only score prokaryotes |
| `bench/score.py` (frozen scorer) | Yes | Reuse the idea, build an algal truth set |
| Spot VM fleet, routing, streaming ingest | No | Rebuild. Xu says agents built his in under two hours |
| Logan, STAT and near-clone pre-filters | No | Rebuild from `docs/search_methodology.md` |
| Hourly queue reranker | No | Rebuild, simpler, with an algal prior |
| Eukaryote confirmation and host-DNA veto | No, one line of description | Design our own (section 3.3) |
| Per-run results and accessions | No, catalog unreleased | Use the 20 named BioProjects now, the full list when it appears |

## 2. Re-mining the data, ranked for algae

Xu's starting pool is reproducible: about 255,000 non-human environmental shotgun runs in NCBI SRA. His ranking is not reusable, because it scored new prokaryotes per dollar and put marine and freshwater pelagic samples last.

### 2.1 Zero-compute ranking

1. **NCBI STAT taxonomy, inverted.** Xu used STAT's per-run k-mer taxonomy to reject host reads. The same table gives the read share for Chlorophyta, Bacillariophyta, Haptophyta, Dinophyceae, Cryptophyceae, Rhodophyta, Phaeophyceae, Eustigmatophyceae and so on. Rank runs by algal read share times run depth. STAT is queryable in BigQuery and Athena, so this costs a few dollars. Caveat: STAT only recognises relatives of sequenced references, so truly novel lineages will be under-scored. Keep an exploration slice for that.
2. **Expected coverage gate.** For each run, estimated coverage of the dominant alga is roughly depth × algal share ÷ genome size. Require about 10x for a 30 to 100 Mb genome. This single rule replaces most of Xu's Logan assemblability filter for our purpose, though Logan unitigs are still a cheap second check.
3. **Flip his host veto.** He removed the eukaryote bonus in host-associated biomes. For us, corals, lichens, sponges, sea slugs, salamander eggs, ciliates and hydra are targets, because their symbionts are algae. Keep the veto only for vertebrate guts.
4. **Mine `library_source = GENOMIC` uploads.** Xu's read-sampling DIAMOND assay found microbes in "host genome" runs. Apply it with algal protein references to coral, lichen, sponge and invertebrate genome projects, and to algal culture genome projects that are non-axenic.
5. **Group by BioProject for co-assembly.** Xu ran single-sample only and says his method is stronger multi-sample. Time series and transects of the same bloom or site are where multi-sample binning pays most for low-abundance eukaryotes.

### 2.2 Habitat priority (my judgment, to be corrected by the pilot)

High: algal blooms and bloom time series, sea ice and polar water, snow algae, lichens, biological soil crusts, coral and other photosymbiotic hosts, acidic and hot-spring mats (Cyanidiales), hypersaline ponds (Dunaliella), wastewater and algal raceway ponds, size-fractionated marine plankton.

Medium: freshwater lakes and rivers, biofilms and periphyton, soda lakes, groundwater-surface interfaces.

Low: animal guts (his best niche, our worst), deep subsurface, vents.

### 2.3 Use his results directly when the catalog is released

His metadata will list source run, BioProject, biome, genome size and compleasm score for all 997 eukaryotes. Classifying those gives a ready list of runs that already yielded algae under his settings, and their BioProject siblings become first-round targets. Until then, the named freshwater, marine, soda-lake and mat BioProjects in the dossier (section 4.6) are reasonable pilot inputs.

## 3. Customising the tools

### 3.1 Solver (`python/opus_onephase/engine.py`, `replicon_filter.py`)

| Change | Where | Why |
|---|---|---|
| Raise or remove the eukaryote size ceiling | `max_genome_bp_euk = 45e6`, line 148 | 45 Mb excludes most algae. Try 150 Mb, then 300 Mb, and watch for over-merging |
| Replace the "eukaryote by absence of bacterial markers" rule with positive evidence | `is_euk_sparse`, line 2119 | Today a bin is eukaryotic if it is big and lacks prokaryote markers. Use eukaryotic BUSCO marker hits and a Tiara-style contig class instead, so small picoalgae (12 to 20 Mb) and contaminated bins are handled properly |
| Add a eukaryotic single-copy term to the energy | The `F_SCG` term, currently switched off for eukaryotes | Without it nothing in the solver penalises merging two algae. Use the algal lineage marker sets |
| Add an organelle track | New code; `bm-scg-m4` already has an `Organelle` bank type and the solver already emits closed circles from 1.5 kb | Plastid and mitochondrial genomes sit at 10 to 1,000 times nuclear depth, so depth-based binning throws them away from their nucleus. Detect them by markers and circularity, emit them as separate bins, and pair them to nuclear bins afterwards by co-occurrence across samples |
| Keep and tune the diploid guard | `DiploidParams` | Already present. Many diatoms are diploid and heterozygous, so this is an advantage of his code |
| Turn on multi-sample mode | `S >= 2` paths | Already implemented, unused in his search |

Things to leave alone at first: `bm-graph`, the depth-noise floor, the embeddings. One risk to test early: memory on the assembly graph for deep co-assemblies. His largest tier was 185 GB RAM for up to 250 Gbp.

### 3.2 Pre-filter (`crates/bm-qc`)

- Rebuild the marker banks (`build_banks.py`) with algal lineage sets in addition to `eukaryota_odb12`. BUSCO odb12 has lineage sets below Eukaryota (I confirmed `trebouxiophyceae_odb12` exists; the exact list for chlorophytes, stramenopiles and others needs checking).
- The intron-tolerant chainer allows gaps up to 5,000 bp and was validated on three fungi only. Validate on algae with different gene structures: Ostreococcus (compact), Chlamydomonas (intron-rich, 64% GC), Phaeodactylum, Emiliania, Cyanidioschyzon. Widen the gap if completeness is under-called.
- The model weights are not published, so the gradient-boosted predictors must be retrained or bypassed. For eukaryotes the marker completeness path does not depend on them.

### 3.3 Confirmation, contamination and host filtering (build new)

1. **Contig domain split:** Tiara, which also labels plastid and mitochondrial contigs. This gives a second, independent organelle signal.
2. **Completeness:** compleasm with the best-fitting lineage set per bin, reporting duplication as the contamination signal. Consider EukCC as a cross-check.
3. **Chimera check:** there is no GUNC for eukaryotes. Build the equivalent: assign each contig's proteins a taxon by DIAMOND or MMseqs2 against a reference protein set, and fail bins whose contigs disagree at phylum level. Xu's `bettergunc` (Rust) is a usable skeleton for the scoring logic.
4. **Host veto, two stages as he describes:** before assembly, STAT read shares (skip runs that are mostly animal or land plant unless they are a symbiosis target). After binning, taxon votes per bin, rejecting Metazoa, Embryophyta and Fungi. The hard case is green algae versus land plants, which share ancestry. Use plastid gene content and order, and marker phylogeny, not just best hits.
5. **Algal identity:** require photosynthesis evidence (a plastid bin paired with the nuclear bin, or nuclear-encoded plastid-targeted genes) before calling a bin an alga rather than a heterotrophic protist.

### 3.4 Novelty and taxonomy

- Xu admits skani ANI is only approximate for eukaryotes and that he did not screen against marine eukaryote catalogs. Screen against: NCBI GenBank and RefSeq algal genomes, JGI PhycoCosm, the Tara Oceans eukaryotic MAG sets (Delmont et al. and Alexander et al.), EukProt, and his own 997 once released.
- Use two tests together: ANI on shared regions, and amino-acid identity over shared BUSCO genes, because short-read eukaryote bins are fragmentary.
- Place genomes with a BUSCO-protein tree, and with 18S (PR2 or SILVA) and plastid markers (rbcL, 16S plastid, tufA) where recovered. `bm-qc` already detects 18S and 28S; extraction would need adding. These marker steps were Gemini's suggestion, not Xu's, but they are standard and sound.

### 3.5 What not to spend effort on

The CheckM2 and GUNC accelerators, the giant-virus track, and the wild-gut search machinery. None helps with algae.

## 4. Phased plan

| Phase | Work | Output | Cloud cost (estimate) |
|---|---|---|---|
| 0. Reproduce | Build the repo. Run `bm-graph` + solver on one public metagenome and on the CAMI Marine benchmark to confirm it works as described | Working fork, known baseline | Under $20 |
| 1. Algal benchmark | Build a truth set: simulated communities from 20 to 30 reference algae across lineages and sizes, with their organelles, bacteria and a host. Add 3 to 5 real samples with known algae. Freeze a scorer | The "cheaply verifiable reward" that made Xu's agent loop work | Under $50 |
| 2. Tool changes | Section 3.1 to 3.3, one change at a time, scored on the benchmark. Start with the size cap, positive eukaryote evidence, and organelle track | Algae-tuned fork with ablation numbers | $50 to $200 |
| 3. Ranking | STAT query over the environmental pool, coverage gate, BioProject grouping, exploration slice | Ranked target list with expected coverage | Under $50 |
| 4. Pilot | 300 to 500 runs across 8 to 10 habitats, including his named pelagic BioProjects. Measure algal genomes per dollar per habitat | Yield table for algae, failure forensics | $300 to $1,000 |
| 5. Campaign | Scale the best habitats with co-assembly, adaptive reranking, novelty screening | Catalog of algal nuclear and organelle genomes | $5,000 to $15,000 |
| 6. Validation | Taxonomy, contamination audit, comparison to existing catalogs, and review by a phycologist before any claim of new species | Defensible result | Small |

Phases 0 to 3 need no fleet and can run on one large cloud VM or a strong workstation. Xu's whole project took about two weeks with agents; phases 0 to 4 are a comparable amount of work.

## 5. Where the cost estimate comes from

- Xu's phase 2 read about 254 Tbp for $4,727, so roughly $0.019 per Gbp read, all in, on Spot VMs.
- Algae need deeper runs. A pilot of 500 runs averaging 30 Gbp is 15 Tbp, about $280 at his rate.
- I multiply by 2 to 3 for larger graphs and memory per sample, co-assembly, and eukaryote QC (compleasm and protein searches are slower per bin than his pre-filtered CheckM2). That gives the $300 to $1,000 pilot range.
- A campaign of 5,000 to 10,000 deep runs is 150 to 300 Tbp, $2,800 to $5,700 at his rate, hence $5,000 to $15,000 after the same multiplier.
- Not included: model usage for the agents. Xu's was sponsored and he gives no figure.

Expect far fewer genomes per dollar than his bacteria. His own run produced 997 eukaryotes against 235,000 prokaryotes, with eukaryotes weighted 4x in the queue. A targeted run should do much better than that ratio, but hundreds to low thousands of algal genomes is the realistic scale, not hundreds of thousands.

## 6. Main risks

1. **His numbers are unreviewed.** The reports are AI-written. Phase 0 exists to check the code does what they say before building on it.
2. **Fragmentation.** His assemblies already have lower contiguity than MEGAHIT, and repeat-rich algal genomes will be worse. Gene-space completeness may be good while contiguity is poor.
3. **Contamination calls for eukaryotes are weaker than for bacteria.** There is no mature equivalent of CheckM2 plus GUNC, so the audit in phase 6 matters more.
4. **Novelty is harder to prove.** Algal reference coverage is sparse, so "no match" can mean new or can mean a known species never sequenced. Marker genes (18S, rbcL) with large reference databases help separate these.
5. **Green algae versus land plant confusion** in host filtering, noted above.
