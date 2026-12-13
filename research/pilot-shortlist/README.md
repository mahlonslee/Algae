# Algae pilot sample shortlist

Built 2026-12-12 for phase 3 (selection) of [algae-adaptation-plan.md](../algae-adaptation-plan.md). The ranked list is [algae_pilot_shortlist.csv](algae_pilot_shortlist.csv): **111 runs from 80 BioProjects**, about 980 Gbp in total with every run capped at 10 Gbp. Only metadata was downloaded. No reads.

## What this is and is not

Xu's exact 255,000-run list and his ranker are not public, so this rebuilds the same kind of pool from NCBI's own tables and ranks it for algae instead of for new bacteria:

- **Pool.** Every public SRA run that is whole-genome shotgun, short-read (Illumina, DNBSEQ, BGISEQ or Element), at least 0.3 Gbp, and either a metagenome from a non-human, non-livestock, non-gut, non-clinical source, or a "host genome" upload from a photosymbiotic host (corals and other cnidarians, sponges, lichens, *Paramecium bursaria* and similar). Metatranscriptomes are excluded. That gives 427,798 runs, of which 389,274 have NCBI STAT taxonomy. This is larger than Xu's pool because the SRA has grown and because it includes host uploads.
- **Algal signal.** NCBI STAT k-mer read counts for the algal clades (Chlorophyta, charophyte algae, Prasinodermophyta, Rhodophyta, Glaucophytes, Cryptophyceae, Haptophyta, Chlorarachniophyceae, Euglenophyceae, Ochrophyta, Dinophyceae) and for every genus and species inside them. 141,653 runs have at least 200 algal reads.
- **Coverage rule from the plan.** Estimated coverage of the dominant alga = min(run size, 10 Gbp) × algal read share × the top genus's share of algal reads ÷ an assumed genome size for that genus (table in `scripts/gsize.py`; literature ballparks). 435 runs reach 20x for a nuclear genome of 150 Mb or less; 1,872 reach 5x.
- **Habitat** comes from the run's organism label and BioSample fields (isolation source, ENVO terms, host), by keyword.

It is a ranked list of candidates for the pre-screen in plan section 4.1 step 2 (`fastq-dump -X 500000` plus DIAMOND), not a final run list. The pre-screen decides.

## The six slices

| Slice | Runs | What it is | How chosen |
|---|---|---|---|
| A. Coverage-ready | 38 | Runs where STAT already predicts 20x or more of one alga at 10 Gbp | Highest score (coverage, habitat priority, dominance), at most 2 per BioProject and 8 per genus |
| B. Lineage balance | 22 | Lineages other than the Mamiellophyceae that STAT over-represents: Pelagophyceae (*Aureococcus*), Eustigmatophyceae, diatoms, Chlorophyceae, *Emiliania*, *Chlorella* symbionts | 3x or more, genome 300 Mb or less, at most 6 per class |
| C. Priority habitats | 26 | Snow and sea ice, lichens, biocrusts, acid hot springs, hypersaline lakes, blooms, ponds and wastewater, polar seas | Best 5 per habitat by algal reads × depth, at most 2 per BioProject |
| D. Symbiont hosts | 14 | *Paramecium bursaria*, coral-reef water, *Cassiopea* jellyfish, sponges, *Peltigera* lichens | Algal reads × depth. Dinoflagellate symbionts are organelle targets only, since their nuclear genomes are about 1 Gb |
| E. Positive controls | 4 | Cultures of known algae with reference genomes (*Phaeodactylum*, *Nannochloropsis*, *Chlamydomonas*, *Chlorella*) | For batch 4a: the workflow should recover these, and the result can be checked against the reference |
| F. Unnamed eukaryote | 7 | Runs where 25 to 85% of reads are eukaryotic but STAT names under 1% as any known alga, with little animal, plant or fungal DNA. Mostly algal production ponds and wastewater | The best candidates for an alga with no reference genome, or a non-algal protist. Pre-screen decides |

Each row's `why` column gives the reason in one line.

## Columns

`stat_algal_pct` is the share of analysed reads STAT assigns to an algal clade. `dominant_genus` and `genus_dominance_pct` give the top algal genus and its share of genus-assigned algal reads. `assumed_genome_mb` and `est_cov_10gbp` apply the coverage rule. `stat_euk_non_animal_fungal_pct` is eukaryotic reads minus animal and fungal reads, which catches algae STAT cannot name. `gbp_used` is the run size capped at 10 Gbp. The `source` and `lat_lon` columns are copied from BioSample.

## Suggested first batch (phase 4a, five samples)

1. `SRR37784535`, positive control, *Phaeodactylum* phycosphere, about 260x. Checks the workflow end to end against a reference genome.
2. `SRR29605924`, Yellowstone acid hot-spring runoff, Cyanidiales at 64% of reads. A small (about 15 Mb) red-algal genome in a simple community.
3. `SRR28595296`, freshwater, *Chlamydomonas*-like alga at 82% of reads, about 70x even for a 115 Mb genome.
4. `SRR37523376`, hypersaline lake, *Nannochloropsis*-like alga at 37% of reads, about 100x.
5. `SRR31615982`, river water column, *Thalassiosira*-like diatom, about 35x.

## Co-assembly sets (several runs of one community, subsampled to about 10 Gbp in total)

- `PRJNA1233604` hot spring, Cyanidiales: SRR32674778, SRR32674777, SRR32674780 (the last is a co-assembly extra, not in the CSV).
- `PRJNA530373` river, *Thalassiosira*: SRR31615982, SRR31615984, SRR31615985, SRR31615986.
- `PRJNA1403615` hypersaline lake, *Nannochloropsis*: SRR37523376, SRR37523348, SRR37523393.

Reserves if any fail: `PRJNA1096632` freshwater *Chlamydomonas* (4 runs) and `PRJNA1075710` estuary *Aureococcus* (3 runs).

## Caveats

1. **STAT only names what has a reference.** A genus name here means "the nearest referenced relative", not the species present. This is why the list leans to Mamiellophyceae (36 of 111), which are well referenced and small, and why lichens, snow algae and dinoflagellates score low. Slices C and F exist to correct for this, and the pre-screen will measure the real share.
2. **Coverage estimates are rough.** They assume STAT counts reflect true abundance and use a genus-level genome size. Read them as an order, not a promise.
3. **Novelty is not checked.** The ranker cannot tell a new species from a known one. Many slice A and B dominants (*Ostreococcus*, *Micromonas*, *Bathycoccus*, *Cyanidioschyzon*, *Thalassiosira*, *Nannochloropsis*) have reference genomes, so their value is new strains and a test of the method. Slices C, D and F carry most of the chance of something new.
4. **Some runs are well above 10 Gbp** (up to 130 Gbp). They are subsampled to 10 Gbp, which the coverage estimate already assumes.
5. **Habitat labels are keyword matches** on BioSample text and can be wrong. Check the `source` column.
6. **Data snapshot**: NCBI's cloud metadata and STAT tables (AWS bucket `sra-pub-metadata-us-east-1`) as of 2026-12-12.

## Reproducing

The scripts in `scripts/` run in order: `meta.py` (metadata pool), `tax.py` (STAT scan, about 230 GB streamed, 30 minutes on 4 cores, keeps about 70 MB), `score.py`, `rank1.py`, `hab.py`, `select.py`, `final.py`. They need `pyarrow`, `pandas` and `requests`, and write to `/tmp/work`. No AWS or Google account is needed.

## Changes

**2026-12-12, revision 2** (from review of the first version):

- The lab-culture flag matched any text containing "culture", so "uncultured" counted as a lab culture. It now matches "culture" only at the start of a word (so "culture", "cultures", "cultured", "co-culture"), and still matches "aquaculture" on purpose: fish-farm tanks fed with cultured *Nannochloropsis* are culture controls, not discovery samples. Organism labels such as "uncultured bacterium" now count as environmental samples. None of the 315 runs labelled "uncultured" ranks high enough to enter the list (best estimate 0.5x).
- Known limits of the new pattern, to fix on the next full rerun: it still flags "culture-independent" in descriptions, and it no longer flags "mariculture" or "pisciculture" (it also stops flagging "horticulture", "subculture" and "monoculture"). Whether any of these changed a pick was not checked separately from the virus fix below.
- Slice D (symbiont hosts) now skips every culture-flagged run, not only virus stocks. No non-virus host run was lost.
- Four runs labelled "Paramecium bursaria Chlorella virus 1" (ERR8049592, ERR8049609, ERR8049610, ERR8049616) are virus stocks grown on lab *Chlorella* cultures, not field *Paramecium* hosts. Runs whose organism is a virus or phage are now marked as lab cultures and left out of the host and lineage slices. They were replaced by DRR345594 (*Paramecium bursaria* host), SRR10571397 (*Acropora millepora* host), and SRR30785880, SRR36721154, ERR17020203 and ERR17020206 (*Chlorella* and *Auxenochlorella* in soil, lake and compost).
- The other 105 runs, the suggested first batch and the co-assembly sets are unchanged. The file format is unchanged.
