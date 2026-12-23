# Credits

This project exists because of other people's work. This file names them, says what we took from each, and gives the reference to cite. It goes beyond what the licences require ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) covers that). If you think someone is missing or credited wrongly, please [open an issue](https://github.com/mahlonslee/Algae/issues).

**If you publish anything based on this project**, cite the works below that your result depends on, not only this repository. That usually means the original pipeline, the data producers (BioProjects) and every tool and database in the steps you used.

## The original pipeline

- **Ryan Xu and the Better-MAGs authors**, [ry-xu/mag-research](https://github.com/ry-xu/mag-research). The whole approach: AI agents as software engineers, the fast assembler and binning solver (copied into [`mag-research-algae/`](mag-research-algae/)), the metagenome search strategy, the QC waterfall and the 95% ANI / 25% AF novelty rule. Xu's code and reports were written by AI agents he steered. There is no paper or preprint yet, so cite the repository.

## Data producers

- **The teams who collected and sequenced the samples.** Every genome this pilot finds is assembled from someone else's public reads: 111 runs from 80 BioProjects in the pilot ([`research/pilot-shortlist/algae_pilot_shortlist.csv`](research/pilot-shortlist/algae_pilot_shortlist.csv), column `bioproject`), and 47 runs from 32 BioProjects in the host shortlist ([`research/host-shortlist/algae_host_shortlist.csv`](research/host-shortlist/algae_host_shortlist.csv)). Any result about a specific genome must cite its BioProject. `mag_submit` keeps the Run, BioSample and BioProject on every deposit.
- **INSDC archives that hold and serve the data:** NCBI SRA (Katz et al. 2022, *Nucleic Acids Res.* 50:D387, doi:10.1093/nar/gkab1053), ENA at EMBL-EBI and DDBJ.
- **Authors of the host reference genomes** that `host_filter` uses to remove host DNA ([`host_filter/hosts/hosts.csv`](host_filter/hosts/hosts.csv)). Cite each assembly's publication or submitter, as listed on its NCBI page. The human T2T-CHM13 reference, screened in every job, is Nurk et al. 2022, *Science* 376:44, doi:10.1126/science.abj6987. About nine assemblies (the `od…`, `oh…`, `py…`, `uc…` and `cb…` names) come from the Wellcome Sanger Institute's Tree of Life programmes, including Darwin Tree of Life and Aquatic Symbiosis Genomics.

| Species | Assembly | Name |
|---|---|---|
| *Homo sapiens* | GCF_009914755.1 | T2T-CHM13v2.0 |
| *Acropora millepora* | GCF_013753865.1 | Amil_v2.1 |
| *Cassiopea andromeda* | GCA_018155075.1 | ASM1815507v1 |
| *Phorbas cf. fictitius* | GCA_985555945.1 | odPhoFict1.hap1.1 |
| *Paramecium bursaria* | GCA_053455385.1 | pb186_2025 |
| *Paramecium bursaria* | GCA_016759055.1 | ASM1675905v1 |
| *Peltigera leucophlebia* | GCA_022814155.1 | ASM2281415v1 |
| *Solorina crocea* | GCA_059056185.1 | SolCro1.0 |
| *Chlorella variabilis* | GCF_000147415.1 | v_1.0 |
| *Micractinium conductrix* | GCA_002245815.2 | ASM224581v2 |
| *Coccomyxa subellipsoidea* | GCF_000258705.1 | Coccomyxa_subellipsoidae_v2.0 |
| *Symbiodinium microadriaticum* | GCA_977109205.1 | pySymMicr2.1 |
| *Cladocopium goreaui* | GCA_947184155.2 | Cgoreaui_SCF055-01_v2.1 |
| *Breviolum minutum* | GCA_000507305.1 | ASM50730v1 |
| *Coccomyxa subellipsoidea* | GCA_040182555.1 | ASM4018255v1 |
| *Coccomyxa viridis* | GCA_964019345.2 | ucCocViri1.2a |
| *Paramecium bursaria* | GCA_043974975.1 | Pb_DK2_H2 |
| *Polytrichum piliferum* | GCA_975525945.1 | cbPolPili2.1 |
| *Sphagnum fallax* | GCA_021442195.1 | S.fallax_v1.1 |
| *Zostera marina* | GCA_059996175.1 | laZosMari18_p1.1 |
| *Spirodela polyrhiza* | GCA_060665495.1 | ASM6066549v1 |
| *Lemna minuta* | GCA_024174645.1 | Salk_lm5633_a03 |
| *Lepraria finkii* | GCA_042464665.1 | ASM4246466v1 |
| *Icmadophila ericetorum* | GCA_022814295.1 | ASM2281429v1 |
| *Lasallia pustulata* | GCA_053477785.1 | ASM5347778v1 |
| *Xylographa vitiligo* | GCA_022813765.1 | ASM2281376v1 |
| *Stereocaulon virgatum* | GCA_042464655.1 | ASM4246465v1 |
| *Hexadella sp. A-XEH1ECDDD* | GCA_977009195.1 | odHexSpea1.1 |
| *Asconema megaatrialia* | GCA_965113215.1 | ohAscMega1.1 |
| *Halichondria panicea* | GCA_963675165.1 | odHalPani1.1 |
| *Trebouxia lynnae* | GCA_040954755.1 | ASM4095475v1 |
| *[Myrmecia] bisecta* | GCA_040144395.1 | ASM4014439v1 |

## Reference databases

| What | Used for | Cite |
|---|---|---|
| NCBI SRA Taxonomy Analysis Tool (STAT) and SRA metadata tables, read from NCBI's public cloud bucket `sra-pub-metadata-us-east-1` (AWS Open Data) | Finding algae-rich runs for the shortlists | Katz et al. 2021, *Genome Biol.* 22:270, doi:10.1186/s13059-021-02490-0 |
| PR2 5.1.1 | 18S and plastid 16S naming, marker seeds, calibration | Guillou et al. 2013, *Nucleic Acids Res.* 41:D597, doi:10.1093/nar/gks1160 |
| UniProtKB/Swiss-Prot | RbcL seed proteins | The UniProt Consortium 2023, *Nucleic Acids Res.* 51:D523, doi:10.1093/nar/gkac1052 |
| EukProt v3 | Eukaryote protein reference for the QC database | Richter et al. 2022, *Peer Community J.* 2:e56, doi:10.24072/pcjournal.173 |
| NCBI RefSeq, GenBank, Taxonomy, Datasets and E-utilities | QC database, rbcL references, lineages, algal genome catalog, sample metadata | Goldfarb et al. 2025, *Nucleic Acids Res.* 53:D243, doi:10.1093/nar/gkae1038 (RefSeq); Schoch et al. 2020, *Database* baaa062, doi:10.1093/database/baaa062 (Taxonomy); O'Leary et al. 2024, *Sci. Data* 11:732, doi:10.1038/s41597-024-03571-y (Datasets); Sayers et al. 2025, *Nucleic Acids Res.* 53:D20, doi:10.1093/nar/gkae979 (GenBank, E-utilities and NCBI resources) |
| OrthoDB 12 / BUSCO odb12 lineage sets (`eukaryota`, `chlorophyta`, `stramenopiles`, …) | Eukaryote completeness markers | Tegenfeldt et al. 2025, *Nucleic Acids Res.* 53:D516, doi:10.1093/nar/gkae987 |
| Pfam and TIGRFAMs marker HMMs, chosen from GTDB's `bac120`/`ar53` marker sets | Xu's single-copy marker scanner | Parks et al. 2022, *Nucleic Acids Res.* 50:D785, doi:10.1093/nar/gkab776 (GTDB); Mistry et al. 2021, *Nucleic Acids Res.* 49:D412, doi:10.1093/nar/gkaa913; Haft et al. 2003, *Nucleic Acids Res.* 31:371, doi:10.1093/nar/gkg128 |
| JGI PhycoCosm | Algal genomes for the novelty catalog | Grigoriev et al. 2021, *Nucleic Acids Res.* 49:D1004, doi:10.1093/nar/gkaa898 |
| Tara Oceans eukaryotic MAGs | Novelty catalog | Delmont et al. 2022, *Cell Genomics*, doi:10.1016/j.xgen.2022.100123; Alexander et al. 2023, *mBio* 14(6), doi:10.1128/mbio.01676-23 |

## Methods we reimplemented or follow

Several packages rebuild a published method in plain Python so it runs on Windows. The ideas belong to these authors:

| Method | Where here | Cite |
|---|---|---|
| skani ANI and aligned fraction | `genome_ani` reproduces skani's two numbers | Shaw & Yu 2023, *Nat. Methods* 20:1661, doi:10.1038/s41592-023-02018-3 |
| 95% ANI species boundary, FastANI fragment averaging | Novelty rule and ANI averaging in `genome_ani` | Jain et al. 2018, *Nat. Commun.* 9:5114, doi:10.1038/s41467-018-07641-9 |
| Mash and FracMinHash sketching, k-mer containment to identity | `genome_ani`, `host_filter` | Ondov et al. 2016, *Genome Biol.* 17:132, doi:10.1186/s13059-016-0997-x; Irber et al. 2022, bioRxiv, doi:10.1101/2022.01.11.475838; Hera et al. 2023, *Genome Res.* 33:1061, doi:10.1101/gr.277651.123 (containment to identity) |
| GUNC clade-separation chimera score | `euk_qc` chimera check | Orakov et al. 2021, *Genome Biol.* 22:178, doi:10.1186/s13059-021-02393-0 |
| MEGAHIT multi-k assembly | `mag-research-algae/crates/bm-graph`, Xu's replacement for MEGAHIT | Li et al. 2015, *Bioinformatics* 31:1674, doi:10.1093/bioinformatics/btv033 |
| minimap2 short-read scoring | `bm-graph`'s in-graph read mapper | Li 2018, *Bioinformatics* 34:3094, doi:10.1093/bioinformatics/bty191 |
| CheckM2 completeness and contamination | Xu's QC thresholds, carried over (CheckM2 is not run here) | Chklovski et al. 2023, *Nat. Methods* 20:1203, doi:10.1038/s41592-023-01940-w |
| MIMAG standard and GSC MIxS checklists (ENA ERC000047) | Quality tiers (completeness and contamination lines; the MIxS checklist's eukaryote HQ rRNA rule, SSU, LSU and 5.8S, as an option) and `mag_submit` metadata | Bowers et al. 2017, *Nat. Biotechnol.* 35:725, doi:10.1038/nbt.3893; GSC MIxS, [github.com/GenomicsStandardsConsortium/mixs](https://github.com/GenomicsStandardsConsortium/mixs) |
| MIMAG lines applied to eukaryotic MAGs; 98% ANI dereplication line for eukaryotes | `euk_qc` tiers; `mag_submit` dereplication report | Boulton et al. 2025, *Sci. Data* 12:204, doi:10.1038/s41597-025-04525-8 (MOSAiC); Delmont et al. 2022, *Cell Genomics*, doi:10.1016/j.xgen.2022.100123 |
| EMBL-EBI genome_uploader 3.1.1 (Apache-2.0) | `mag_submit`: ENA's accepted metagenome list, field names and upload table format | [github.com/EBI-Metagenomics/genome_uploader](https://github.com/EBI-Metagenomics/genome_uploader) |

## Tools the pipeline runs

| Tool | Cite |
|---|---|
| Tiara | Karlicki et al. 2022, *Bioinformatics* 38:344, doi:10.1093/bioinformatics/btab672 |
| compleasm | Huang & Li 2023, *Bioinformatics* 39:btad595, doi:10.1093/bioinformatics/btad595 |
| BUSCO | Manni et al. 2021, *Mol. Biol. Evol.* 38:4647, doi:10.1093/molbev/msab199 |
| EukCC 2 (optional, Linux; reported beside the grade) | Saary et al. 2020, *Genome Biol.* 21:244, doi:10.1186/s13059-020-02155-4 |
| DIAMOND | Buchfink et al. 2021, *Nat. Methods* 18:366, doi:10.1038/s41592-021-01101-x |
| MetaEuk | Levy Karin et al. 2020, *Microbiome* 8:48, doi:10.1186/s40168-020-00808-x |
| Prodigal / Pyrodigal | Hyatt et al. 2010, *BMC Bioinformatics* 11:119, doi:10.1186/1471-2105-11-119; Larralde 2022, *JOSS* 7:4296, doi:10.21105/joss.04296 |
| HMMER / pyhmmer | Eddy 2011, *PLoS Comput. Biol.* 7:e1002195, doi:10.1371/journal.pcbi.1002195; Larralde & Zeller 2023, *Bioinformatics* 39:btad214, doi:10.1093/bioinformatics/btad214 |
| BLAST+ | Camacho et al. 2009, *BMC Bioinformatics* 10:421, doi:10.1186/1471-2105-10-421 |
| MAFFT | Katoh & Standley 2013, *Mol. Biol. Evol.* 30:772, doi:10.1093/molbev/mst010 |
| FastTree 2 | Price et al. 2010, *PLoS ONE* 5:e9490, doi:10.1371/journal.pone.0009490 |
| IQ-TREE 2/3 with UFBoot2 (optional) | Minh et al. 2020, *Mol. Biol. Evol.* 37:1530, doi:10.1093/molbev/msaa015; Wong et al. 2026, *Mol. Biol. Evol.* msag117, doi:10.1093/molbev/msag117 (IQ-TREE 3); Hoang et al. 2018, *Mol. Biol. Evol.* 35:518, doi:10.1093/molbev/msx281 |
| barrnap | T. Seemann, [github.com/tseemann/barrnap](https://github.com/tseemann/barrnap) |
| sra-tools | NCBI, [github.com/ncbi/sra-tools](https://github.com/ncbi/sra-tools) |
| ENA Webin / Webin-CLI | EMBL-EBI (deposit target for `mag_submit`; nothing is submitted automatically) |

Software and services: NumPy, SciPy, pandas, Numba, pyarrow, pytest, libdeflate, zlib, the Rust toolchain, and the AWS CLI and EC2 for cloud assembly. The other tools Xu used and benchmarked against (MetaBAT2, SemiBin2, VAMB, DAS Tool, skani, GUNC and more) are listed in [his README](https://github.com/ry-xu/mag-research#readme).

## Compute and funding

- **D. Slee** (project owner): the Claude Max subscription that the project's Claude work runs on, the API credit that comes with it and its usage, the PC that builds and tests the code and will run the pilot, and any cloud spend (none yet). From December 2026.

The Claude subscription, the share of its app, desktop and web usage spent on this project, the included API credit used, and the compute hours provided (PC, cloud or other) are logged per period (weekly, monthly, quarterly and yearly) in [research/contribution-log.md](research/contribution-log.md).

## How the work was done

Most of the code and reports in this repository were written by Claude (Anthropic), working as an AI agent directed by the project owner, mirroring how Xu's agents worked. That is a disclosure, not authorship: responsibility for the project's choices and any errors stays with the owner.
