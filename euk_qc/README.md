# euk_qc: eukaryote contamination and quality check for algal bins

A standalone rebuild of the eukaryote confirmation step in Ryan Xu's genome-discovery pipeline (`ry-xu/mag-research`), which his repo describes in one line and does not publish: *Tiara, compleasm with `eukaryota_odb12`, two-stage animal/plant host-DNA veto*. It is written from that description and the plan in `research/algae-adaptation-plan.md` section 3.3, and adapted for algae.

Pure Python standard library (3.9 or newer), no compiled parts, so it runs the same on native Windows and Linux. It does not run the heavy tools itself. It reads their outputs, so each tool can come from wherever it runs (Tiara in its own Python 3.9 env, DIAMOND as the official Windows binary, compleasm or BUSCO on Linux, or the ported `bm-qc`/`bm-scg-m4` scanner on Windows).

It does not touch the solver or the marker scanner. It runs on the bins they produce. The one exception is `scan-markers`, a thin wrapper that runs the scanner for completeness (below).

## What it checks, per bin

| Step | Xu (as described) | Here |
|---|---|---|
| Contig domain labels | Tiara | Tiara labels and protein taxon votes (DIAMOND), combined per contig |
| Organelles | Not described | Plastid and mitochondrial contigs are found from Tiara's second stage, from hits to organelle-encoded proteins, or from cyanobacteria- or alphaproteobacteria-like votes on a contig that is circular or at least 3x nuclear depth. They are written to separate FASTA files and are **not** counted as bacterial contamination |
| Prokaryote decontamination | Not described | Contigs voted Bacteria or Archaea (at least 2 loci), or labelled prokaryote by Tiara without eukaryote votes, are removed. So is a contig whose votes name no domain but lean prokaryote: under half of its locus weight is eukaryote-only and over half is bacterial or mixed (a locus is *mixed* when its top hits include both a prokaryote and a eukaryote) |
| Prokaryote bin screen | Tiara | Two independent counts over the input contigs, before cleaning. By votes: a bin with under 75% of its locus weight eukaryote-only is rejected (`eukaryote_locus_share`). By Tiara (with `--tiara`): a bin with over half of its Tiara-classified bp called bacteria, archaea or prokarya is rejected (`tiara_prokaryote_fraction`). A bin rejected as not a eukaryote is labelled `d__Bacteria` (or `d__Archaea`), never with a eukaryote class. Why this is needed: bacterial genes often have a bacterial contaminant of a eukaryote reference set among their top hits (in batch 1, mostly EukProt's *Dinobryon pediforme* set), so their votes reached no domain and the contigs were kept as unknown |
| Host veto, stage 1 | "Two-stage animal/plant veto" | Contig level, two ways. By genes: a contig is host when at least half its vote weight lies in Metazoa, Embryophyta or Fungi **and** the median identity of those hits is at least 70%. By DNA (with `--host-screen` from `host_filter`): a contig is host when at least 30% of its sampled 21-mers occur in a host reference genome. The DNA match catches host repeats and non-coding DNA that have no protein hits, and the host's own mitochondrion, so it is applied before the organelle rules. A DNA match on a contig whose genes vote algal is kept and flagged `host_reference_conflict`, since host assemblies can contain symbiont contigs. Host contigs are removed from the bin |
| Host veto, stage 2 | | Bin level: rejected when host contigs were at least half the input, or the remaining contigs are still dominated by a host clade at high identity. At low identity it only flags, because that is what a streptophyte alga looks like |
| Green alga vs land plant | Not described | Each locus votes with the LCA of its hits within 10% of the best bitscore, so a gene that hits *Arabidopsis* and *Chlamydomonas* equally votes Viridiplantae, not Embryophyta. Low-identity land-plant hits never count as host |
| Completeness and duplication | compleasm, `eukaryota_odb12` | Any BUSCO-style table (BUSCO 5/6, compleasm, or the per-bin tables `scan-markers` writes with the Windows scanner), **recomputed after cleaning**, so markers on removed bacterial contigs do not count. Before and after are both reported |
| Diploids | Not described (handled in his solver) | Duplicated markers whose copies all sit at 70% of nuclear depth or less look like haplotigs of a heterozygous diploid. They are reported separately and, by default, not counted as contamination |
| One locus written twice | Not described (his solver deduplicates) | A duplicated marker whose copies are the same DNA (the shorter copy shares at least 80% of its 21-mers with the longer one, either strand: about 99% identity or more) is one gene that the assembler wrote into two contigs, for example a short contig contained in a longer one, or two contigs whose ends share a unitig. It is reported as `duplication_identical_copies` and not counted in effective duplication. Paralogs and a second organism's copy share almost no 21-mers, so they stay duplicated. Switch off with `"collapse_identical_copies": false` |
| Chimera (GUNC for eukaryotes) | None exists | On the cleaned contigs, the share of taxonomically assigned bp outside the dominant clade at domain, kingdom and phylum (fail above 5% and 50 kb), and class (warning above 10%). Unassigned contigs are neutral, so a novel alga with few database hits is "not assessable" rather than failed |
| Two algae in one bin | | Duplicated markers whose copies sit on contigs of different phyla raise `may_hold_two_eukaryotes` |
| Algal identity | Not described | `alga` (algal lineage and at least 20 kb of plastid), `algal_lineage_no_plastid`, `plastid_bearing_unplaced`, `not_algal`, or `undetermined` |
| Hold-out grading | Xu's discipline for prokaryotes | `--marker-subset` grades with only the hold-out half of a marker set, so the markers that guided binning do not grade it |

Tiers (all thresholds in `src/euk_qc/params.py`, overridable with `--config params.json`). Since 18 December 2026 they follow field practice for eukaryotic MAGs rather than Xu's unpublished tiers; the reasons and sources are in `research/field-standards/euk-mag-quality-standards.md` in the project files:

- Effective duplication is raw duplication minus identical copies minus haplotig-like copies (the latter only with ploidy awareness on).
- **Duplication** in the tier is **raw** marker duplication (`"tier_duplication": "raw"`), the measure EukCC, BUSCO and published eukaryotic MAG studies use. The effective value is always reported beside it; `"tier_duplication": "effective"` grades on it instead, as before 18 December 2026. `duplication_tier` in the output is the value the tier used. Identical copies therefore count against the tier until they are removed (`dedup_bin.py`).
- **HQ**: completeness at least 90% and duplication under 5% (MIMAG's lines, as the MOSAiC catalogue applies them to eukaryotes), plus nuclear rRNA. With the default `"hq_rrna_rule": "any"`, a nuclear 18S or 28S in the bin or linked to it is enough (as in Xu's `bm-qc` eukaryote HQ tier; a 5.8S alone is not). `"hq_rrna_rule": "all"` asks for each of `hq_rrna_types` (default 18S, 28S and 5.8S), the GSC MIMAG checklist's high-quality draft for a eukaryote (MIxS `assembly_qual`: LSU, SSU and 5.8S). Which rule the project uses is still Dan's decision; no published eukaryotic MAG catalogue requires rRNA at all. `"hq_requires_rrna": false` drops the requirement. A bin that meets the marker lines without the rRNA is MQ with `hq_markers` true and the missing types in `missing_rrna`; `hq_rrna_rule` says which rule applied.
- **MQ**: completeness at least 50%, duplication at most 10%.
- **Relative completeness.** Some lineages cannot reach 100% on their own BUSCO set, even as finished genomes: on `rhodophyta_odb12.2` (built from 7 species) the Cyanidiophyceae score 85 to 95% and the Bangiales 66 to 70%. So `run` also grades each bin on a **kept list**: the set's genes that are complete in every finished reference genome of the bin's clade (`src/euk_qc/data/kept_lists/`, one file per clade and set). On it, finished Cyanidiophyceae genomes score 98 to 100%, and on simulated partial bins it stays within 1 to 2 points of the true share of the genome (`research/completeness-ceiling` in the project). The deepest list whose clade is among the bin's dominant clades and whose set matches the table's set exactly is used. **When that list comes from at least 3 reference genomes (`relative_min_refs`) and leaves at least 300 markers (`relative_min_markers`), the HQ/MQ/LQ lines are applied to the relative completeness** (flag `tier_on_relative_completeness`, column `tier_basis` = `relative`). Otherwise it is reported only (`relative_completeness_uncalibrated`). The `completeness` column always holds the raw score on the whole set. A red alga with no kept list is flagged `lineage_ceiling_unknown`. Lists are also matched to the tool that made the marker table (`# grader:` in the list; `bm-scg-m4` for `scan-markers` tables, `compleasm` for compleasm tables), because the two find different genes: on finished *Galdieria* genomes the scanner finds 300 to 460 fewer genes than compleasm. Packaged lists, each for both graders: Cyanidiophyceae (6 references; 757 genes for bm-scg-m4, 1,205 for compleasm), Galdieriales (4; 832, 1,366), Bangiales (3; 794, 976), and Cyanidiales (2; reported only). `"relative_tiering": false` keeps every tier on raw; `"relative_completeness": false` turns it all off. Duplication is still counted on the whole set.
- **LQ**: passes the checks but below MQ.
- **rejected**: host veto, chimera fail, or not a eukaryote bin (eukaryote-labelled bp under half of eukaryote plus prokaryote-labelled bp, eukaryote-only loci under 75% of the locus weight, or Tiara calling over half the bp prokaryotic).

Lineage labels: each locus takes the LCA of its top hits, each contig the CAT-style majority of its loci, the bin the walk in `bin_lineage`. A lineage that has no name at a rank but has one deeper (NCBI gives Chrysophyceae no phylum) does not share a name another lineage has at that rank, so labels such as `p__Evosea;c__Chrysophyceae` cannot arise. Where NCBI's classification is known to put an algal group in the wrong class, `taxonomy.RANK_OVERRIDES` corrects it: the Cyanidiales, Galdieriales and Cavernulicolales read `c__Cyanidiophyceae`, not NCBI's `c__Bangiophyceae`.
- Xu's "strict" score (completeness minus 5 times the tier duplication) is reported as `strict_score`.
- **Reported, never graded**: a second marker set (`--reference-markers`, normally `eukaryota_odb12`) scored the same way after cleaning, and EukCC 2's completeness, contamination and lineage (`--eukcc`), so the bins can be compared with Tara Oceans, MOSAiC and other catalogues. EukCC runs on the uncleaned bin; it needs more than about 16 GB of RAM (EukCC 2.3.1's epa-ng placement was killed at 14 GB on a 15 GB machine), and `eukcc folder` needs `--no_merge` to score bins as they are. The solver bins with `eukaryota_odb12` (`--algae`), so the score on that set reads high.

## Use

```
pip install -e euk_qc            # or: set PYTHONPATH=euk_qc\src  (Windows)  /  export PYTHONPATH=euk_qc/src

python -m euk_qc commands --bin bin.fa     # prints the Tiara, DIAMOND, compleasm/BUSCO and barrnap commands

python -m euk_qc run --bins bins/ --out qc_out \
    --tiara tiara_out.txt \
    --diamond bins.diamond.tsv --taxdump taxdump/ \
    --organelle-subjects organelle_proteins.tsv \
    --markers compleasm_out/ --rrna bins.rrna.gff
```

Inputs, all optional except `--bins`:

| Option | Format |
|---|---|
| `--bins` | FASTA files or folders (`.fa .fna .fasta`, gzipped too). Depth and circularity are read from headers (`depth=`, `cov=`, `multi=`, SPAdes `_cov_`, `circular=true`, and the solver's `_circ` name token as in `b1_c0_len2000_circ`) unless `--depth` / `--circular` are given |
| `--tiara` | Tiara `out.txt` (one file for all bins is fine) |
| `--diamond` | DIAMOND `--outfmt 6 qseqid sseqid pident length qstart qend evalue bitscore staxids`. blastx on contigs (hits are grouped into loci by position) or blastp on predicted proteins (Prodigal `contig_N` or MetaEuk `T|contig|...` ids). Change the column list with `--diamond-columns` |
| `--taxdump` or `--lineages` | NCBI `nodes.dmp` + `names.dmp`, or a TSV `key <tab> d__...;k__...;p__...;Embryophyta;c__...` keyed by taxid or subject id |
| `--organelle-subjects` | TSV `subject <tab> plastid|mitochondrion` for organelle-encoded reference proteins |
| `--markers` | One table, or a folder holding `<bin>.full_table.tsv`, `<bin>.tsv` or `<bin>/**/full_table.tsv` (what `scan-markers` writes). `--markers-format generic` with `--marker-list` for a plain `marker contig start end` hit list |
| `--rrna` | barrnap GFF3 or `contig <tab> type` |
| `--reference-markers` | A second marker table or folder (same forms as `--markers`, format `--reference-markers-format`), normally `eukaryota_odb12`; reported as `reference_completeness` and `reference_duplication` |
| `--eukcc` | EukCC 2 `eukcc.tsv` (and `bad_quality.tsv`, flagged `eukcc_bad_quality`); bins matched by file name |
| `--host-screen` | `host_filter screen` per-contig TSV (see `host_filter/README.md`). Thresholds: `--host-kmer-min-containment` (0.3), `--host-kmer-min-hits` (3). Containment is recomputed from the `host_hits` and `sampled` counts, not read from the rounded `containment` column, so the call matches host_filter's |

### Completeness on Windows: `scan-markers`

compleasm and BUSCO need Linux. On Windows, completeness comes from the ported `bm-scg-m4` scanner (the one fixed in solver package 1 to find 97 to 99% of the markers HMMER finds in *Ostreococcus*):

```
python -m euk_qc scan-markers --bins bins\ --out markers\ --threads 24 ^
    --lineage D:\Algae_Data\busco\chlorophyta_odb12 D:\Algae_Data\busco\stramenopiles_odb12
python -m euk_qc run --bins bins\ --out qc_out --markers markers\ ...
```

- **One scanner run for all bins** per lineage set (`bm-scg scan --bank euk:hmms`), so the threads are used well. The scanner is `--scanner`, else `BM_BM_SCG_M4` (the variable the solver already uses), else `bm-scg` on PATH.
- **Lineage sets** are BUSCO odb12 lineage folders (`hmms\*.hmm` and `scores_cutoff`). With several, each bin is graded with the set that finds most of its markers, as BUSCO's automatic lineage choice does; `lineages.tsv` records the choice and every set's score. If a folder holds `bacteria_blind.txt` (the kept list from solver package 1b), only those markers are used, so markers that also fit bacteria or organelles cannot inflate a score; `--all-markers` turns that off. Do not grade with `eukaryota_odb12` when the solver bins with it (`--algae`): markers that guided binning flatter the grade. Give a set for every algal group the samples may hold: best-of only chooses among the sets it is given, and batch 1's whole *Cyanidioschyzon merolae* genome read 48.6% (LQ) on `stramenopiles_odb12.2` because no red algal set was given (about 95% on a red algal set). For red algae add `rhodophyta_odb12.2`. scan-markers warns when some sets have a kept list and others do not, since their scores are then not filtered alike.
- **Set check.** `run` reads which set a marker table was made with from its header (scan-markers, BUSCO and compleasm write it) and records it as `marker_set` (qc.json and a column of `summary.tsv`, after `duplication_identical_copies`). When the bin's dominant lineage has a set of its own (Rhodophyta, Chlorophyta and its classes, Viridiplantae, Bacillariophyta, Stramenopiles, Alveolata, Euglenozoa) and the bin was graded on a set that does not fit it, the bin is flagged `marker_set_mismatch`: its completeness reads low. The tier is not changed. `eukaryota` fits every bin; a table that does not name its set is not judged. The mapping is the `clade_marker_sets` parameter (`{}` turns the check off).
- **HMMER confirmation.** When pyhmmer is installed (`pip install pyhmmer`, or `pip install -e euk_qc[rescore]`) and the scanner build has `--emit-aa`, every hit's protein is rescored with real HMMER and kept only at or above the BUSCO cut-off, as the solver's in-loop scan does. That removed the scanner's extra duplicate calls in package 1b. `--rescore on` makes this required, `off` skips it; the default `auto` falls back to the scanner's own calls with a warning.
- **Output**: `<bin>.tsv` per bin, a BUSCO-style table holding every marker of the chosen set (Complete, Duplicated or Missing, with contig and position), read by `run` with the default `--markers-format busco`; `lineages.tsv`; and `scan_markers.log`. Contig ids are kept as in the bins.
- The scanner is run from the lineage folder with relative bank paths, because it splits `--bank kind:path:list` at colons and would cut an absolute Windows path at the drive letter.

Outputs of `run` in `--out`: `summary.tsv` (one row per bin), `<bin>.qc.json` (everything), `<bin>.contigs.tsv` (each contig's class and the reason), `<bin>.nuclear.fa`, `<bin>.plastid.fa`, `<bin>.mitochondrion.fa`, `<bin>.removed.fa`, and `params.json` with the exact thresholds used. A FASTA is written only when it has contigs; a rerun into the same folder deletes the four FASTA files of each bin it checks first, so none is left over from the last run.

The `lineage` column of `summary.tsv` is the bin's consensus lineage, domain to class, from the assigned nuclear contigs weighted by bp. At each rank a name needs more than half of the bp of all contigs that do not name another taxon higher up. Contigs with no name at the rank count in that total too, whether their lineage ends higher up or skips the rank. So a small contaminant cannot set a rank, and neither can a small resolved part of a bin known mostly only as Eukaryota. When most of the bp has no name at a rank, the rank is left out and the walk goes on with the same contigs: NCBI gives diatoms and other stramenopiles no kingdom, so a diatom bin reads `d__Eukaryota;p__Bacillariophyta;c__Bacillariophyceae`. Otherwise the walk stops at the first rank where no name has a majority. A bin of 35% diatom, 25% haptophyte and 40% green alga reads `d__Eukaryota`.

The bin `lineage` (domain to class) is a bp-weighted majority walk over the kept nuclear contigs with at least two assigned loci: at each rank a name is kept only when it holds more than half of the vote of the contigs that agree with the ranks above. A rank that the bin's own lineage lacks (NCBI gives no kingdom to stramenopiles, red algae, haptophytes, cryptophytes or dinoflagellates) is skipped rather than ending the lineage, so a diatom reads `d__Eukaryota;p__Bacillariophyta;c__Bacillariophyceae`, and a few green contigs in it cannot add `k__Viridiplantae`.

### Organelles outside the bins: `euk_qc organelles`

Plastids and mitochondria sit at 10 to 1,000 times nuclear depth, so a depth binner often puts them in small bins of their own or emits them as closed circles, away from their nucleus. `run` only sees organelle contigs that stayed inside a nuclear bin. `organelles` handles the rest of a sample:

```
python -m euk_qc organelles --seqs small_bins_and_circles/ --out org_out \
    --bins-summary qc_out/summary.tsv --circular-glob "ns1circ*" \
    --diamond hits.tsv --taxdump taxdump/ --organelle-subjects organelle_proteins.tsv --tiara tiara_out.txt
```

1. **Typing.** Each contig gets the same rules as inside a bin (host DNA first, then organelle-protein hits, Tiara, cyanobacteria- or alphaproteobacteria-like votes on a circular or deep contig). "Deep" here means at least 3x the deepest nuclear bin in the sample. A circular or deep contig whose DIAMOND votes say eukaryote (Tiara alone is not enough: deep nuclear repeats have no genes) but name no organelle is `organelle_untyped`: an organelle, type unknown. A linear file over 1 Mb is never untyped organelle. A file is a plastid, mitochondrion or untyped organelle when organelle contigs make up most of its length.
2. **Pairing with a nuclear bin.** By lineage first: the consensus of the organelle genes' *eukaryote* hits (cyanobacterial and alphaproteobacterial hits say nothing about which alga it is) against each non-rejected bin's lineage in `summary.tsv`, domain to class. The bin agreeing to the deepest rank, at least phylum, wins; a tie is left unpaired and the candidates listed. A bin naming a different taxon at a shared rank is never a candidate, so a coral mitochondrion is not paired with a green alga. An untyped organelle is paired only by lineage. A plastid or mitochondrion with no lineage to phylum or deeper is paired only when the sample has exactly one candidate (one algal bin for a plastid) and the organelle is deeper than that nucleus; that pairing is flagged when the only evidence is bacteria-like votes, since a bacterial plasmid looks the same.

Outputs: `organelles.tsv` (one row per file: type, size, depth, circular, lineage, paired bin and why), `organelle_contigs.tsv` (each contig's class and reason), `paired.tsv` (per nuclear bin: paired plastid, mitochondrion and untyped bp and files), `<bin>.paired_plastid.fa`, `<bin>.paired_mitochondrion.fa`, `<bin>.paired_untyped.fa`, and `unpaired.<type>.fa`. A rerun into the same folder deletes these FASTA files from the last run first; other files are left alone.

Pairing across samples by co-occurrence is not done: it needs the same organelle in many samples.

**The organelle protein list.** Typing works best with `--organelle-subjects`, a list of the organelle-encoded proteins in the DIAMOND database. Without it, a plastid whose genes hit the alga itself is only `organelle_untyped` (the placement step can still call it a plastid from its rbcL or plastid 16S). To make one, add the RefSeq organelle proteins to the database and list them:

```
# from https://ftp.ncbi.nlm.nih.gov/refseq/release/plastid/ and .../mitochondrion/
python -m euk_qc organelle-subjects --plastid plastid.1.protein.faa.gz --mitochondrion mitochondrion.1.protein.faa.gz --out organelle_proteins.tsv
```

Memory: the full NCBI taxonomy takes about 1 GB in Python; DIAMOND hits are held only for contigs in the given bins. Well within 64 GB.

## Reference database (build-db)

`[qc] diamond_db`, `taxdump` and `organelle_subjects` all come from one build. On the PC, after DIAMOND is installed:

```
.\euk_qc\scripts\build_qc_db.ps1 -PlanOnly                     # a few minutes: picks the genomes, prints the size estimate
.\euk_qc\scripts\build_qc_db.ps1 -DbDir 'D:\Algae_Data\db' -Diamond 'C:\bio\bin\diamond.exe'
```

The script is a wrapper for `python -m euk_qc build-db --out D:\Algae_Data\db --diamond C:\bio\bin\diamond.exe` (standard library only, so no setup beyond Python). It is resumable: run the same command again after a network error, a reboot or Ctrl+C, and it skips finished downloads and steps. It refuses to overwrite a finished `algae_ref.dmnd`; delete that file to rebuild. Failed RefSeq downloads get one automatic retry. If no more than 10 (or 2% of the picks) still fail, usually assemblies that are withdrawn or have no protein file, the build goes on without them and lists them in `algae_ref.build.json` (the same rule as genome_ani). More than that stops it before `makedb` (exit code 3) as a likely network or NCBI problem; rerun, or add `--allow-missing`. If the final self-test fails, the database is left as `algae_ref.tmp.dmnd` and not put in place.

What goes in (the plan's "EukProt plus RefSeq algae, protists and representative plants, animals, fungi and bacteria"):

| Source | Chosen how | Taxid of each protein |
|---|---|---|
| RefSeq annotated assemblies, from NCBI's `assembly_summary_refseq.txt` | First matching rule: every alga and protist (one assembly per species); land plants one per family; lichen-forming fungi (Lecanoromycetes, Eurotiomycetes) one per genus; other fungi one per order; corals and sponges one per genus; vertebrates one per class; other animals one per order; cyanobacteria one per genus; other bacteria and archaea one per family. A lineage without that rank is grouped at the next rank up. Within a group: NCBI reference genome first, then the most complete assembly level, then the newest. If its protein file is missing the next one is tried | The assembly's taxid |
| RefSeq release `viral` protein files | All (most viral RefSeq assemblies have no per-assembly protein file, so viruses come from here) | From the `[Organism]` in the header, within Viruses; a name not found is kept as Viruses |
| RefSeq release `plastid` and `mitochondrion` protein files | All | From the `[Organism]` in the header (via names.dmp, including synonyms; a name not found falls back to its genus, then to Eukaryota) |
| EukProt v3 (figshare, 5.5 GB archive) | Every data set except animals, fungi and land plants (RefSeq covers those) and species that RefSeq already gave. `--eukprot-all` keeps them all; `--no-eukprot` leaves EukProt out | From the species name, then the genus, then the deepest UniEuk clade NCBI knows |
| NCBI taxdump | | |

Outputs in `--out` (`-DbDir`):

| File | Use |
|---|---|
| `algae_ref.dmnd` | `[qc] diamond_db`. Built with `--taxonmap`, `--taxonnodes` and `--taxonnames`, so hits carry `staxids` |
| `taxdump\` (`nodes.dmp`, `names.dmp`, `merged.dmp`, `delnodes.dmp`) | `[qc] taxdump`. The same copy the database was built with; keep them together |
| `organelle_subjects.tsv` | `[qc] organelle_subjects`: every plastid- and mitochondrion-encoded reference protein |
| `algae_ref.plan.tsv` | The RefSeq assemblies chosen, by rule |
| `algae_ref.build.json` | Protein counts per source, EukProt and organelle name matches, DIAMOND version, and a self-test result |
| `_cache\` | Downloads. Delete after the build, or pass `-Clean` |

Size and time (estimates; `-PlanOnly` prints the real figure for the day's RefSeq): roughly 8 to 15 GB of RefSeq protein FASTA, under 1 GB of organelle proteins and up to about 7 GB from EukProt, so a `.dmnd` of roughly 12 to 25 GB. Peak disk use, with the cache, is about twice that. Most of the time is download (about 2,000 NCBI files and the EukProt archive, a few hours on a home connection); `makedb` takes well under an hour on 24 threads.

The build ends with a self-test: it searches a sample of the database's own proteins and fails unless they come back with a taxid. Rules can be replaced with `--rules rules.json` (a list like `DEFAULT_RULES` in `src/euk_qc/refdb.py`), and `--max-assemblies 30` makes a small trial database.

Known limits: proteins from one RefSeq non-redundant `WP_` accession found in two picked bacteria get the first one's taxid (this only blurs taxa within a picked family). EukProt transcriptome data sets carry some contaminant proteins under the protist's name, as all such collections do; the per-locus LCA and the 2-locus minimum blunt this, and `--no-eukprot` is there to compare. Two sets are worse than that: EP00970, filed as the dinoflagellate *Alexandrium tamarense*, holds *Thalassiosira pseudonana* (diatom) proteins, and it made every *T. pseudonana* bin `not_algal`. EP00982, filed as the pelagophyte *Pelagococcus subviridis*, holds *Micromonas pusilla* (green alga) proteins in the same way and made that alga look chimeric. `build-db` leaves both out, and `run` and `organelles` ignore their hits in databases that already have them (`ignore_eukprot_sets` in params.py), so no rebuild is needed.

## Tests

```
cd euk_qc
python -m pytest
```

97 tests (6 skip without DIAMOND or pyhmmer): every parser against its tool's real output format, and synthetic bins with known truth for each rule above (clean alga, bacterial contamination with shared markers, a deep cyanobacteria-like plastid, a circular mitochondrion, coral host contigs, a host-dominated bin, tied land-plant and green-alga hits, a divergent streptophyte, two algae from different phyla, a novel alga with few hits, a heterozygous diploid, a bacterial bin, short contigs, the bin lineage for a diatom, a split bin and mostly unresolved contigs), and eight for the host-genome screen (non-coding coral contigs removed only with the screen, the host mitochondrion, the algal-genes guard and turning it off, a bin made mostly of sponge, host contigs left out of the nuclear depth, the table reader and its rounded containment), twenty-one for `organelles` (two algae each getting their own plastid circle and a linear mitochondrion, ties, conflicting and shallow lineages, host mitochondria, deep repeats not called organelles, a diatom bin from `run` pairing its plastid, the solver `_circ` name, reruns into the same folder, and the protein-list helper), nine for `scan-markers` with a stand-in scanner that takes the real one's arguments and writes its hits table (tables mapped back to bins whose contig ids clash, every marker listed, `run` scoring the tables, the kept list reaching the scanner and matching versioned ids, a relative scanner path, the best lineage per bin, a missing scanner, and HMMER rescoring with real profiles built by pyhmmer, including a scanner build without `--emit-aa`), and eleven for `build-db` against a local mirror of the NCBI and EukProt files in their real formats (the genome picks, fallback to the next assembly when a protein file is missing, stopping when one cannot be fetched, merged taxids, resumed, complete-but-unrenamed and corrupt downloads, a stale taxdump checksum, a rebuild with other options not reusing the old combined FASTA, bracketed organism names, organelle and EukProt taxids including a genus name shared with an animal, and, with a DIAMOND binary, the full build followed by the pilot's own `diamond blastx` and `euk_qc run`). CI runs them on Windows and Linux with the official DIAMOND builds, and runs `build_qc_db.ps1` in Windows PowerShell 5.1.

## Not validated yet

The thresholds are first guesses from the plan, checked only on synthetic bins. Before the pilot they should be calibrated on real bins with known answers: the T1 (*O. tauri*), T2 (pond, *N. oceanica*), T4 (*Chlamydomonas*) and T5 (plant host) tiers of the solver test kit are the obvious set. Things to watch there: how many contigs DIAMOND can assign at all for each alga (this sets whether the chimera check is assessable), whether the 70% identity host rule is right for coral and lichen hosts, and the haplotig depth rule on the diploid diatom (T7).
