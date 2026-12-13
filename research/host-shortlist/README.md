# Algae second-wave shortlist: host-genome samples

Built 2026-12-13 as the second wave after [the pilot shortlist](../pilot-shortlist/README.md). The list is [algae_host_shortlist.csv](algae_host_shortlist.csv): **47 runs from 32 BioProjects**, about 380 Gbp once each run is capped at 10 Gbp. None of these runs, and none of their BioSamples, is in the first list, and no BioSample appears twice. Only metadata was downloaded, no reads.

## The short answer

Host-genome uploads carry much less algal DNA than the idea suggests. Only 5 of the 47 runs have enough of one alga for a nuclear genome (3 to 8x at 10 Gbp), and 4 of those 5 are coral-reef water rather than host tissue. The other 42 are **marker and organelle targets**. They hold 1 to 60 Mbp of algal reads, which is enough to pull out the multi-copy 18S rRNA and plastid rbcL genes, and often a plastid or mitochondrial genome, but not a nuclear one. That is still useful because the plan's "reference gap" step (section 4.2, marker placement) needs exactly these markers from algae that have no genomes: lichen photobionts, moss and duckweed epiphytes, sponge-associated algae and *Chlorella* symbionts.

## What was searched

- **Pool.** Every public SRA run that is whole-genome shotgun, short-read (Illumina, DNBSEQ, BGISEQ or Element) and at least 0.3 Gbp, and either:
  - a **host-genome upload** (library source GENOMIC) whose organism is a eukaryote that is not itself an alga, and not a mammal, bird or reptile, or
  - a **host-associated metagenome** whose organism label is coral, coral reef, sponge, lichen, moss, seagrass, ascidian, salamander and similar (31 labels, listed in `scripts/meta.py`).

  That is 1,531,806 runs (1,519,203 host uploads of 73,000 organisms, plus 12,603 host metagenomes). This is wider than the first wave, which only took host uploads from known photosymbiotic hosts. Here every eukaryote upload was scanned, in the way Xu found microbes in datasets labelled as host genomes.
- **Algal signal.** The same NCBI STAT read counts as wave 1, for the same algal clades. 17,498 runs have at least 200 algal reads.
- **Host group** comes from the uploaded organism's NCBI lineage (lichen fungus, cnidarian, sponge, ciliate, bryophyte, duckweed and other aquatic plants, mollusc, and so on), or from the metagenome label. It is not a keyword match on free text, which makes it more reliable than wave 1's habitat field.
- **Coverage rule.** The same as wave 1: min(run size, 10 Gbp) × algal read share × top-genus share ÷ assumed genome size (`../pilot-shortlist/scripts/gsize.py`). The new column `alg_mbp_10gbp` is the total algal DNA, in Mbp, in the first 10 Gbp of the run.

## What was thrown out, and why

Most algal reads in host uploads are not discoveries:

1. **Lab feed.** Ciliates (*Oxytricha*, *Tetmemena*), copepods, rotifers, *Daphnia*, mosquito larvae and *Trichoplax* are grown on lab algae. Their uploads carry *Chlamydomonas*, *Tetradesmus* or *Rhodomonas* at up to about 0.9% of reads. These runs are excluded when the host is not a known photosymbiont and the top genus is a common feed or lab alga (`LABFEED` in `scripts/final.py`).
2. **Lab contamination.** Rice, *Prunus*, banana and fungal uploads (*Pyricularia*, *Schizophyllum*) with *Chlamydomonas* or *Auxenochlorella* at 0.1 to 6% of reads. These are cross-contamination from labs that also grow model algae. They are excluded because only photosymbiotic hosts are kept.
3. **Reference artefacts.** *Emiliania*, *Volvox*, *Chondrus* and *Guillardia* show up as the top alga, at under 0.1% of reads, in tapeworms, frogs, fish and bryozoans. One genus at a constant low level across unrelated animals looks like contaminated reference genomes in STAT's database, not real algae. Host uploads with these genera under 0.1% are excluded unless the host is a filter feeder (sponge, cnidarian, ascidian), where real plankton is expected. The rule applies to host uploads only, so a few sponge and reef-water metagenomes with low *Emiliania* remain in slice H; treat those as the weakest rows.
4. **Classic symbionts are nearly invisible.** *Hydra viridissima*, *Ambystoma*, *Elysia*, *Tridacna*, *Exaiptasia*, *Spongilla*, *Symsagittifera* and most *Cladonia* and *Usnea* uploads show under 0.01% algal reads, even though these hosts carry algae in life. Either the uploads used symbiont-free tissue or cultured partners, or STAT may lack a usable reference for the symbiont (*Oophila*, *Trebouxia*). This list cannot tell which. The pre-screen can.

After the filters and removing wave 1's runs and BioSamples, 2,627 runs from photosymbiotic hosts have at least 200 algal reads, and 189 have at least 3 Mbp.

## The two slices

| Slice | Runs | What it is | How chosen |
|---|---|---|---|
| G. Host nuclear | 5 | One alga at 3x or more nuclear coverage at 10 Gbp: 4 coral-reef water runs (*Micromonas*, *Bathycoccus*), 1 *Paramecium tritobursaria* (*Chlorella* symbiont) | Highest coverage, genome 150 Mb or less, at most 2 per BioProject in the slice |
| H. Photobiont marker | 42 | Lichens 10, coral-reef water 4, coral and jellyfish samples 6, sponges 6, mosses and liverworts 6, duckweed and other aquatic plants 6, *Paramecium bursaria* and *P. tritobursaria* 4 | At least 3 Mbp of algal reads (1 Mbp for lichens) and 5,000 reads, ranked by algal Mbp, at most 2 per BioProject in the slice, one run per BioSample, quota per host group |

The `why` column gives the reason in one line, and says when a BioProject also appears in wave 1.

## Columns

The same as wave 1, in the same order, so the pilot runner reads this file unchanged (set `shortlist` in `pilot.toml` to this file, or use `--slice G H`). Slices are named G and H so they never clash with wave 1's A to F. Two columns are new, just before `why`:

- `host_group`: the host's group, from its NCBI lineage or metagenome label.
- `alg_mbp_10gbp`: Mbp of algal reads in the first 10 Gbp. As a rough guide, a 150 kb plastid genome holding 5 to 20% of algal reads reaches 10x at about 7 to 30 Mbp, and 18S rDNA (tens to thousands of copies) needs far less.

`habitat` is `symbiont_host` for every row, so when the pilot runner picks host genomes for the host-DNA screen, set them per job (`[host.by_job]`) or by `host_group`, not by habitat. `stat_euk_non_animal_fungal_pct` here also subtracts land-plant reads, unlike wave 1. Coverage is rounded to 2 decimals and percentages to 4, because the values are small.

## How this addresses the gaps in wave 1

Wave 1's README lists three gaps that this wave was meant to help with:

- **Lichens, snow algae and dinoflagellates score low** (wave 1 caveat 1). Lichens now have their own quota of 10 runs, with a lower bar because STAT under-counts their photobionts. Dinoflagellates are still organelle targets only, since Symbiodiniaceae nuclear genomes are about 1 Gb. Snow algae are not host-associated, so this wave does not help with them.
- **The list leans to Mamiellophyceae.** Wave 2 is mostly Trebouxiophyceae (25 of 47: *Coccomyxa*, *Chlorella*, *Myrmecia*), which is the lineage that lichens, mosses and ciliates host. 13 runs are still Mamiellophyceae, from coral-reef water, coral metagenomes and sponges.
- **Novelty is not checked.** Still true. But lichen and moss *Coccomyxa*-like photobionts and duckweed *Chlorella*-like epiphytes are where STAT's genus name is most likely to mean "nearest referenced relative" rather than the species present, so these runs carry a good chance of something new at the marker level. One warning: every moss, liverwort and lichen run shows *Coccomyxa* at 90 to 100% of genus-assigned reads. That uniformity may be STAT's reference set pulling all small trebouxiophytes to one genus, so the markers, not the genus label, will say what is there.

## Caveats

1. **Coverage is low by design.** Only slice G is a candidate for a nuclear genome. For slice H, plan for markers and organelles, and use the pre-screen to drop runs whose algal reads are too few.
2. **STAT's genus is the nearest reference.** *Coccomyxa* in a lichen or moss may be *Trebouxia*, *Asterochloris* or *Elliptochloris*. *Chlorella* in duckweed may be any small trebouxiophyte.
3. **Plant hosts can leak.** Moss, liverwort and duckweed plastid reads can be mis-assigned to green algae. The pre-screen should check that the algal hits are not plastid genes shared with the host.
4. **Some runs are large.** The biggest is 131 Gbp. Every run is capped at 10 Gbp, as in wave 1. For slice G, the `why` column says what coverage the whole run would give.
5. **Three runs are single-end**, all from coral-reef project PRJNA545004, and two of them are in slice G (SRR9182872, SRR9182862). The pilot runner skips single-end runs unless `assemble_single` is set, so slice G shrinks to 3 runs until it is.
6. **Three BioProjects overlap wave 1**: the *Paramecium bursaria* project PRJNA1524536, the *Acropora* project PRJNA593014 and lichen project PRJNA616181 (7 runs in all). The runs and BioSamples are different, and the `why` column flags each case. Three BioProjects (PRJNA1028846, PRJNA545004, PRJNA1524536) have 3 runs each across slices G and H.
7. **Data snapshot**: NCBI's cloud metadata and STAT tables (AWS bucket `sra-pub-metadata-us-east-1`) as of 2026-12-12, the same snapshot as wave 1.

## Reproducing

Run the scripts in `scripts/` in order: `taxo.py` (NCBI taxonomy), `meta.py` (host pool, writes `pool2.parquet`, about 2 minutes), `info.py` (STAT run summaries), `tax.py` (STAT scan, about 230 GB streamed, 40 minutes on 4 cores), `score.py`, `rank1.py`, `final.py`. They need `pyarrow`, `pandas` and `requests`, write to `/tmp/work`, and need `rfile.py` and `../pilot-shortlist/scripts/gsize.py` copied into `/tmp/work`. `final.py` reads the wave 1 CSV to remove duplicates. No AWS or Google account is needed.
