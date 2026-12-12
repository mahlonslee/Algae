# Adapting Xu's pipeline and search to microalgae and algae

Written 2026-12-11. Companion to [ryan-xu-pipeline-dossier.md](ryan-xu-pipeline-dossier.md). Code references are to `ry-xu/mag-research` at commit `e03c9bf`.

## Short answer

Yes, it is feasible, with two honest limits.

1. Only about half of what Xu ran is public. The assembler, solver, pre-filter and tool speed-ups are in the repo under MIT (three speed-ups are GPL-3.0 and one BSD). The cloud fleet, the queue ranker, the pre-assembly filters, the Tiara/compleasm wrapper and the host-DNA veto are not in the repo and have to be rebuilt from the descriptions in his reports.
2. Short-read metagenomes will give good genomes for small algae (roughly up to 100 Mb) and fragmentary ones for large algae. Lifting the size cap is a code change; getting enough sequencing depth on a 500 Mb dinoflagellate or seaweed genome is not. For macroalgae, the realistic product from metagenomes is plastid and mitochondrial genomes plus marker-gene detections, not nuclear genomes.

A pilot costs a few hundred dollars of cloud compute, or nothing but electricity on the workstation described in section 7, which is now the pilot plan. A full campaign is probably $5,000 to $15,000 in the cloud. These figures are my estimates, explained in section 5.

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
| 4. Pilot | On the workstation (section 7): 100 to 150 runs capped at 10 Gbp, chosen for high algal read share, across 6 to 8 habitats. Measure algal genomes per run-hour per habitat | Yield table for algae, failure forensics | Electricity only, roughly $20 to $40. Cloud equivalent of the original 300 to 500 run pilot: $300 to $1,000 |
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

## 7. Running the pilot on the workstation

Hardware as given: AMD Threadripper 2970WX (24 cores, 48 threads), 64 GB RAM, Samsung 970 PRO 512 GB NVMe (Windows system disk, 477 GB formatted), WD Red 4 TB hard disk (D:), GTX 1650 4 GB, Intel AC-3168 Wi-Fi, Windows.

### 7.1 Verdict

Phases 0 to 4 fit on this machine. The binding limit is the 64 GB of RAM, not the CPU. It rules out Xu's deep-sample tiers and large co-assemblies, so the pilot is reshaped around samples where algae dominate the reads rather than deep, diverse samples. The full campaign (phase 5) does not fit in a reasonable time and stays a cloud job, or a much smaller local one.

Every number in this section that is not a hardware fact is an estimate until phase 0 measures it on this machine. Xu's repo gives no absolute run times.

### 7.2 What the hardware allows

| Resource | Limit | Consequence |
|---|---|---|
| RAM 64 GB | Xu gave 28 GB per job for inputs of 0.65 to 9.5 Gbp, 92 to 95 GB for 9.5 to 18 Gbp, and 185 GB above that | One assembly at a time, input capped at about 10 Gbp with `bm-graph --max-bases` and `--max-ram-gb 44`. His two deeper tiers exceed this machine |
| CPU 24 cores | Older Zen+ cores, and on the 2970WX half the cores have no memory channels of their own, so memory-heavy jobs stop scaling well before 48 threads | Start assembly at 24 threads on the memory-attached cores and run QC on the rest (see 7.3a) |
| NVMe 477 GB | Shared with Windows; free space not yet known | Needs about 150 GB free: Linux environment and tools 30 GB, reference databases 40 GB, scratch 60 GB, headroom. Check free space first |
| Hard disk 3.6 TB | About 150 MB/s sequential, slow for random access | Good for downloaded read archives, finished bins and logs. Never use it as assembly scratch or for databases |
| Wi-Fi AC-3168 | Single-antenna 802.11ac, realistically 10 to 30 MB/s | A typical 3 to 5 GB read archive takes 2 to 8 minutes. The whole pilot is about 400 to 600 GB of downloads, under a day of transfer in total. Check for an internet data cap |
| GTX 1650 | Not used | Xu's only GPU path is Apple Metal. Everything runs on CPU |

### 7.3 Setup on Windows

Option A, recommended to start: WSL2 with Ubuntu 24.04.

1. `wsl --install -d Ubuntu-24.04`.
2. Create `%UserProfile%\.wslconfig` so WSL can use most of the machine (by default it takes only about half the RAM):
   ```
   [wsl2]
   memory=54GB
   processors=48
   swap=32GB
   ```
   This leaves about 10 GB for Windows. Close heavy Windows applications during runs; the screenshot showed 15.7 GB already in use.
3. Keep code, databases and scratch inside the Linux filesystem (`~/`), which lives on the NVMe. Reach the hard disk at `/mnt/d` only for sequential copies of archives and results, because WSL access to Windows drives is slow.
4. Install: `build-essential`, `libdeflate-dev`, `zlib1g-dev`, Rust via rustup, Python 3.12 with `uv`, `sra-tools`, `awscli`, and a conda-style environment (micromamba) for compleasm, Tiara, DIAMOND or MMseqs2, and skani. Then build Xu's repo as its README describes. Its Makefiles already have an x86-64 path.
5. Turn off sleep and pause Windows updates for the duration of a batch.

Option B, better for multi-week runs: install Ubuntu natively as a dual boot. It gives all 64 GB to the job, handles this CPU's unusual memory layout better than Windows, and avoids WSL disk overhead. It needs disk space carved out for it, which is tight on a 477 GB drive.

### 7.3a Thread placement on the 2970WX

Task Manager shows virtualization enabled, so WSL2 will run without a firmware change.

This CPU is four 6-core dies in one package, and only two of them are wired to the memory slots. The other two reach RAM through their neighbours, so anything that streams through tens of GB (k-mer counting, graph building) runs noticeably slower on those 12 cores, while steps that fit in cache (HMM marker searches, compleasm alignment) are barely affected.

- **Memory-bound steps** (`bm-graph` assembly and read counting, the solver's graph load): confine them to the two memory-attached dies, which is 12 cores and 24 threads. Expect little or no gain from the other 24 threads, and possibly a loss.
- **Cache-bound steps** (`bm-scg-m4` and `bm-qc` marker scans, Tiara, compleasm, DIAMOND or MMseqs2 searches against the small database): run these on the two compute-only dies at the same time. This is why 7.4 pairs one assembly with QC of the previous sample.
- **On native Linux** this is one command per job. Run `numactl --hardware` first; the two nodes that list memory are the attached ones (normally 0 and 2). Then use `numactl --cpunodebind=0,2 --membind=0,2` for assembly and `numactl --cpunodebind=1,3` for QC.
- **Under WSL2** the virtual machine normally hides this layout from Linux, so `numactl` cannot place jobs correctly and Windows decides where threads land. Check with `numactl --hardware` inside WSL; if it shows a single node, the practical setting is simply fewer assembly threads (start at 24, compare with 16 and 48). This is the strongest technical reason to prefer the native Linux option for the pilot proper.
- Phase 0 should time one sample each way (24 pinned threads if possible, 24 unpinned, 48 unpinned) and fix the setting from the result. The split above is the expected outcome, not a measured one.

### 7.4 Pilot design changed to fit

1. **Pick samples by algal read share, not depth.** Expected coverage is roughly reads kept × algal share ÷ genome size. With a 10 Gbp cap, a run that is 30% one alga with a 50 Mb genome gives about 60x, which is plenty. A run that is 2% algae gives 4x, which is useless. So the ranking step (phase 3) keeps only runs with a dominant alga at an estimated 15x or more within the first 10 Gbp. This favours blooms, snow and ice algae, lichens, photobioreactors and raceway ponds, hot-spring and acid mats, hypersaline ponds, non-axenic algal cultures, and symbiont-rich host libraries. It drops open-ocean and soil samples from the local pilot.
2. **Genome size target: up to about 100 Mb.** Set the solver ceiling to 150 Mb for the pilot. Larger algae are out of reach at this depth regardless of the cap.
3. **Download, then process; do not stream.** Xu streamed reads straight into the assembler. Over Wi-Fi a dropped connection would kill a run, so fetch each `.sra` to the hard disk with a resumable client (`aws s3 cp --no-sign-request` from the `sra-pub-run-odp` bucket, or `prefetch`), then pipe it locally with `fasterq-dump --stdout` into `bm-graph`. Run downloads as a background queue a few samples ahead of the assembler, and delete or keep archives as disk allows (3.6 TB holds the whole pilot).
4. **One assembly at a time, QC alongside.** Assembly gets about 24 threads and 44 GB. The eukaryote checks for the previous sample (Tiara, compleasm, taxon votes) run concurrently on about 16 threads and under 8 GB.
5. **Co-assembly only in miniature.** Total input across samples must stay near the same 10 Gbp, for example four samples from one bloom time series at 2.5 Gbp each. That is still enough to test whether multi-sample mode helps, which is one of the main open questions.
6. **Small reference databases.** Use BUSCO lineage sets (a few GB), Tiara (tiny), and a reduced protein database for taxon votes: EukProt plus RefSeq protists, algae, a few plants, animals, fungi and bacteria, about 10 to 30 GB. The full NCBI nr database is too large for this disk and is not needed.
7. **Ranking query.** The NCBI taxonomy table for all runs is hosted in BigQuery and Athena. That one query is the only cloud step; it should fall within free-tier limits or cost a few dollars.

### 7.5 Size and duration

My estimate, derived from Xu's cost per run and an assumed Spot price for his VMs, is roughly 18 virtual-CPU hours per 10 Gbp sample on his hardware. On this workstation that is about 1.5 to 3 hours per sample including eukaryote QC, so 8 to 16 samples a day.

- Phase 0 (reproduce and time one sample at three thread counts): 1 to 2 days.
- Phases 1 and 2 (benchmark and tool changes): the simulated benchmark is small, so each test cycle is minutes to an hour. Wall time here is set by the engineering, not the machine.
- Phase 4 pilot: 100 to 150 runs in about two weeks of continuous running. Power draw near 350 W under load is about 8 kWh a day.

If phase 0 shows the machine is twice as slow as estimated, halve the pilot rather than extend it. Sixty well-chosen runs still give a usable yield table.

### 7.6 What exceeds this machine, and the fallback

| Item | Why it does not fit | Fallback |
|---|---|---|
| Samples deeper than about 10 Gbp | Xu needed 92 GB or more | Cap reads at 10 Gbp. For the few samples worth reading deeper, rent one cloud VM; at his rates that is well under $1 per sample |
| Large co-assemblies | Memory grows with total input | Subsampled mini co-assemblies as above |
| metaSPAdes as a comparison baseline | Memory hungry on metagenomes | Use MEGAHIT or Xu's `megahit_99` (9 to 12 GB) as the baseline |
| GTDB-Tk, full skani GTDB index (46.6 GB), CheckM2, GUNC | Prokaryote tools, large databases | Not needed for algae. If bacterial bins are wanted later, Xu's `skani_turbo` uses a 224 MB index |
| Full nr protein database | Disk | Reduced database in 7.4 |
| Full campaign of thousands of runs | Months of wall time | Cloud, or accept a smaller local campaign |

### 7.7 Optional upgrades, in order of value

1. A wired Ethernet cable to the router. Usually free, and it removes the Wi-Fi risk and speeds downloads several-fold.
2. RAM to 128 GB. This is the one upgrade that changes what is possible: it opens Xu's 9.5 to 18 Gbp tier and real co-assemblies. Check the motherboard's supported configurations first.
3. A second NVMe drive of 1 to 2 TB for the Linux environment, databases and scratch, which also makes the native Linux option comfortable.

None of these is needed to run the pilot as written.
