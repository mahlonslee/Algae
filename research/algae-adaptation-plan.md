# Adapting Xu's pipeline and search to microalgae and algae

Written 2026-12-11. Companion to [ryan-xu-pipeline-dossier.md](ryan-xu-pipeline-dossier.md). Code references are to `ry-xu/mag-research` at commit `e03c9bf`.

## Short answer

Yes, it is feasible on the existing PC, running Windows with WSL2, with no upgrades. Revised 2026-12-11 on that basis.

The fixed hardware changes the strategy more than the tools. Xu won on volume: 62,000 samples, cheap per sample, accepting that 60% yielded nothing. On one 64 GB workstation the budget is roughly 40 to 80 samples, so the plan is built to get the most out of each sample instead. Section 4 lists what that changes, section 5 gives the phases, and section 6 the machine setup.

Three limits to keep in view:

1. Only about half of what Xu ran is public. The assembler, solver and pre-filter are in the repo. His fleet, sample ranker and eukaryote confirmation step are not. At this scale most of the missing pieces are not needed anyway.
2. With 64 GB of RAM, reads are capped at about 10 Gbp per sample, so only samples dominated by an alga are worth running, and realistic targets are genomes up to about 100 Mb. Seaweeds and other large algae yield organelle genomes, not nuclear ones.
3. The realistic outcome is tens of well-checked algal genomes and a validated method, not a catalog of thousands.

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

## 4. What changes when the sample count is small

Xu's design choices were driven by cost per sample across tens of thousands of runs. With tens of runs the trade-offs reverse.

| Xu's choice at scale | Why he made it | Our choice at 40 to 80 samples |
|---|---|---|
| Statistical ranker, hourly reranking, 60% of runs wasted | Selection had to be automatic and cheap | Hand-built shortlist. Every candidate is pre-screened before it is run (4.1), so almost no run is wasted |
| 4-k fast assembly mode | Quality mode cost 42 to 56% more CPU for a small gain | 6-k quality mode (`--klist 21,31,49,73,95,119`, no `--fast`). CPU time is not our constraint |
| His pipeline only | It recovered 2.5 to 12 times more genomes per CPU-hour | Run his pipeline and a standard one (MEGAHIT plus a binner) on every sample and keep the better bin for each genome. His own tests show the standard route recovers slightly more per sample in some single-sample cases |
| Kept sub-1 kb pieces in output bins | Recovers low-coverage sequence | Drop them at output (`--min-contig-len 1000`). His forensics show this removes most chimera failures at no cost |
| `bm-qc` pre-filter and known-species pre-strip | Saved QC compute on 6.6 million bins | Skip both. Run the real checks on every eukaryotic bin. This also removes the need to retrain his unpublished model weights |
| Tool speed-ups (11 rewrites) | Iteration time and fleet cost | Skip all of them except `megahit_99` as the baseline assembler |
| Single-sample mode only | Simpler fleet | Small co-assemblies where a study has several samples of the same community (total input still about 10 Gbp) |
| Bulk automated novelty by ANI | 285,000 genomes to screen | Each genome checked individually: marker genes, protein identity, and a tree |
| No organelle handling | Not his target | Dedicated organelle assembly per sample |

The consequence for effort: section 3's tool work shrinks. The solver changes in 3.1 stay (size ceiling, positive eukaryote evidence, organelle handling, multi-sample). Section 3.2 (rebuilding `bm-qc`) is dropped. Section 3.3 and 3.4 stay but run per genome with existing tools rather than as a custom high-throughput stage.

### 4.1 Sample selection becomes the main lever

1. **Shortlist by metadata and taxonomy.** Query the NCBI STAT taxonomy table (hosted in BigQuery, free tier or a few dollars; the only cloud step) for runs with a high algal read share, then filter by habitat from section 2.2 and by the studies in the dossier. Aim for about 300 candidates.
2. **Pre-screen each candidate for a few minutes.** `fastq-dump -X 500000` fetches only the first half-million reads over the network. Classify them against a small algal and host protein set to measure the real algal share and which lineage dominates. This costs about 150 MB of download per candidate and replaces Xu's Logan and ranker machinery.
3. **Apply the coverage rule.** Estimated coverage = 10 Gbp × algal share ÷ expected genome size. Keep runs at 20x or more. A 30% share of a 50 Mb alga gives 60x.
4. **Balance the final list by hand** across lineages and habitats (green algae, diatoms, haptophytes, red algae, symbionts, extreme habitats), about 60 runs plus reserves, with two or three small co-assembly sets.

### 4.2 Per-sample workflow

1. Download the `.sra` to the hard disk, then pipe locally into `bm-graph` with `--max-bases` at 10 Gbp and `--max-ram-gb 44`.
2. Solver with the algae changes; emit bins with pieces under 1 kb dropped.
3. In parallel on spare threads: `megahit_99` plus a standard binner on the same reads.
4. Organelles: Tiara labels plastid and mitochondrial contigs; assemble them separately with an organelle assembler such as GetOrganelle (to be confirmed as the best current choice) and pair them to nuclear bins.
5. Every eukaryotic bin from both routes: compleasm with the best-fitting lineage set, taxon votes per contig against the reduced protein database, host and contaminant removal, 18S and rbcL extraction.
6. Pick the better bin per genome, record why, and write a one-page record per genome.

## 5. Phases

| Phase | Work | Output | Wall time (estimate) |
|---|---|---|---|
| 0. Setup and reproduce | WSL2 setup (section 6). Build the repo. Run one public sample end to end at 16, 24 and 48 threads to measure time and peak memory | Working fork; measured hours and GB per sample, which resets every estimate below | 2 to 3 days |
| 1. Algal benchmark | Simulated communities from 20 to 30 reference algae with organelles, bacteria and a host, sized to fit 10 Gbp. A frozen scorer | The test that tells us whether a change helps | 2 to 3 days |
| 2. Solver changes | Section 3.1 only, one change at a time against the benchmark | Algae-tuned solver with before and after numbers | 1 to 2 weeks, mostly engineering |
| 3. Selection | Section 4.1 | About 60 chosen runs with measured algal share | 2 to 3 days |
| 4a. First batch | 5 samples through the full per-sample workflow. Fix what breaks | Proven workflow | 2 to 3 days |
| 4b. Second batch | 20 samples. Review yield per habitat and lineage, adjust the remaining list | First yield table | About a week |
| 4c. Main batch | Remaining 35 to 55 samples, plus the co-assembly sets | Candidate algal genomes | 1 to 2 weeks |
| 5. Validation | Per-genome novelty and contamination review, tree placement, and a phycologist's read before any claim of a new species | Defensible result | 1 week |

Cost is electricity, roughly $2 a day under load, plus model usage for the agents.

Timing: I estimate 4 to 6 hours per sample with quality-mode assembly, the second pipeline and organelle work, so 4 to 6 samples a day. That is derived from Xu's costs and an assumed cloud price, not measured; phase 0 replaces it with a real number. If the machine is twice as slow, cut the main batch rather than extend it.

Realistic expectation: if two thirds of pre-screened samples yield a medium-quality or better algal genome, that is 30 to 50 genomes, of which the novel ones will be a minority. Organelle genomes should be more numerous than nuclear ones.

## 6. Machine setup: Windows with WSL2, as is

Hardware: Threadripper 2970WX (24 cores, 48 threads), 64 GB RAM, 512 GB NVMe system disk, 4 TB hard disk (D:), GTX 1650, Wi-Fi.

### 6.1 Setup

1. `wsl --install -d Ubuntu-24.04`. Virtualization is already enabled.
2. Create `%UserProfile%\.wslconfig`:
   ```
   [wsl2]
   memory=54GB
   processors=48
   swap=32GB
   ```
   By default WSL takes only about half the RAM. This leaves about 10 GB for Windows, so close heavy Windows applications during runs.
3. Keep code, databases and scratch inside the Linux filesystem (`~/`), which sits on the NVMe. Use the hard disk at `/mnt/d` only for sequential copies of downloaded archives and finished results, because WSL access to Windows drives is slow.
4. Install `build-essential`, `libdeflate-dev`, `zlib1g-dev`, Rust via rustup, Python 3.12 with `uv`, `sra-tools`, `awscli`, and a micromamba environment for compleasm, Tiara, DIAMOND or MMseqs2, MEGAHIT and a binner. Build Xu's repo per its README; the Makefiles have an x86-64 path.
5. Turn off sleep and pause Windows updates during a batch.

### 6.2 Limits and how the plan respects them

| Resource | Limit | How it is handled |
|---|---|---|
| RAM 64 GB (54 GB to WSL) | Xu used 28 GB per job up to 9.5 Gbp and 92 GB or more beyond | One assembly at a time, 10 Gbp cap, `--max-ram-gb 44`. Second pipeline and QC share the remaining ~10 GB, so MEGAHIT runs after the main assembly if memory is tight |
| CPU | Only two of the four dies connect directly to memory. WSL2 normally hides this layout, so jobs cannot be pinned to the right cores | Do not assume 48 threads is fastest for assembly. Phase 0 times 16, 24 and 48 and fixes the setting. Marker searches and alignments are less sensitive and can use whatever is left |
| NVMe 477 GB | Shared with Windows | Needs about 150 GB free: tools 30, databases 40, scratch 60, headroom. Check before starting; if short, move the WSL disk image's bulk data rather than the scratch |
| Hard disk | Slow for random access | Archives and results only. 60 samples is about 250 GB of downloads |
| Wi-Fi | 10 to 30 MB/s realistic | Download first, then process. A background queue stays a few samples ahead. Check for an internet data cap |
| GPU | Not usable | Xu's GPU path is Apple-only |

### 6.3 What does not fit, and what we do instead

| Item | Instead |
|---|---|
| Samples that need more than 10 Gbp | Not selected. The pre-screen and coverage rule exclude them |
| Large co-assemblies | Subsampled sets totalling about 10 Gbp |
| metaSPAdes | MEGAHIT or `megahit_99` (9 to 12 GB) |
| Full nr protein database | Reduced set: EukProt plus RefSeq algae, protists, and representative plants, animals, fungi and bacteria, 10 to 30 GB |
| GTDB-Tk, CheckM2, GUNC, large skani indexes | Prokaryote tools, not used |
| Thousands of samples | Out of scope |

## 7. Main risks

1. **Xu's numbers are unreviewed and his reports are AI-written.** Phase 0 checks the code before anything is built on it. Running a standard pipeline alongside also means the project does not depend on his solver working well for algae.
2. **Memory is the unknown.** His 28 GB figure is for prokaryote-dominated samples in fast mode. Quality mode on a eukaryote-rich sample may need more. If phase 0 shows 10 Gbp does not fit, lower the cap to 6 to 8 Gbp and tighten the coverage rule.
3. **Fragmentation.** Repeat-rich algal genomes will assemble in small pieces from short reads. Gene-space completeness can be good while contiguity is poor.
4. **Eukaryote contamination checks are weaker than bacterial ones.** With few genomes, each can be audited individually, which is the advantage of the small scale.
5. **Novelty is harder to prove** because algal references are sparse. Marker genes with large databases (18S, rbcL) separate "new" from "known but never genome-sequenced".
6. **Green algae versus land-plant confusion** in host filtering.

## Appendix: cloud reference

If the method works and a larger run is ever wanted: Xu's measured rate was about $0.019 per Gbp read on Spot VMs. Allowing two to three times that for deeper runs and eukaryote checks, 500 runs at 30 Gbp would cost roughly $300 to $1,000 and 5,000 to 10,000 runs roughly $5,000 to $15,000. Both are estimates.
