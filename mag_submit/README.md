# mag_submit: get the pilot's algal genomes ready for NCBI and ENA

Turns the pilot's results into a deposit-ready package for metagenome-assembled genomes (MAGs): it picks the bins worth depositing, cleans their FASTA to the archives' rules, fills the MIMAG sample metadata from the source SRA samples, checks everything, and writes the files each archive asks for. **It never submits anything.** Uploading stays a manual step, after a person has read the checks.

Pure Python standard library, 3.11 or newer, native Windows. Optional: `genome_ani` from this repository, for the one-MAG-per-species check.

## What it reads

| Input | From |
|---|---|
| `report\pilot_bins.tsv` | `python -m pilot_runner report` (tier, completeness, contamination, calls, review flags, genome ANI) |
| `results\<job>\qc\euk_qc\<bin>.nuclear.fa`, `.plastid.fa`, `.mitochondrion.fa`, `summary.tsv` | euk_qc, archived by the runner (cleaned contigs, nuclear depth, rRNA genes found) |
| `results\<job>\placement\bins.tsv` | algae_markers (the full 18S / plastid lineage, for the proposed names) |
| `results\<job>\qc\organelles\<bin>.paired_*.fa` | only with `paired_organelles = true` |
| `pilot.toml` and the shortlist | the runs behind each job (co-assemblies included), habitat, BioSample, coordinates |
| NCBI E-utilities | `fetch-metadata` only: the source runs' instrument and the source BioSamples' date, place and environment |

## Steps on the PC

```
cd "C:\LLM Projects\Algae_ID\mag_submit"
set PYTHONPATH=src
copy submission.example.toml submission.toml          (then fix the lines marked ADJUST)

python -m mag_submit fetch-metadata --config submission.toml
python -m mag_submit build --config submission.toml --dry-run      (tables and checks only)
python -m mag_submit build --config submission.toml
```

Run `build` again whenever the report changes or after editing a table below; it is quick and always rebuilds from the inputs, and removes the FASTA and manifests of MAGs no longer taken. `--dry-run` writes the tables and checks but no FASTA or manifests. `fetch-metadata` writes `source_metadata.tsv` (one row per SRA run). Correct any value there by hand: fetching again only fills empty cells (`--refresh` replaces them).

### 1. What gets taken

Only nuclear bins in tier HQ or MQ are considered. The tier is euk_qc's own (the `qc_tier` column of `pilot_bins.tsv`, or `tier` in a report written before that column existed). The pilot report can raise a bin from MQ to HQ when placement found its nuclear 18S, but euk_qc found no rRNA gene in it, so it is submitted as MQ (medium quality, `rRNA_presence` False). A bin that euk_qc graded HQ on relative completeness but whose stated completeness is under 90% is also described as medium quality, because the archives judge by the stated figure. Of those:

| Status | When |
|---|---|
| **skip** | call `rejected`, `host` or `not_algal`; not shown to be an alga; a positive control (slice E); the species already has a published genome (genome ANI ≥ 95%, `include_known_species` to keep them); or a lower-quality copy of a species already taken from the same habitat (below) |
| **hold** | the pilot report flags it for review (`needs_review`). Look at it, then add it to `approve` in submission.toml or set `status` to `include` in `overrides.tsv` |
| **include** | everything else |

**One MAG per species.** ENA asks for one MAG per species per biome. The taken MAGs are compared with each other using `genome_ani` (95% ANI over 25% of the genome, the same rule as the novelty check); in each group of the same species and habitat the MAG with the best completeness − 5 × contamination is kept. A MAG that genome_ani calls `not_assessed` (mostly contigs too short to assess) does not make a pair from its own search; it can still be paired from the other MAG's. Such a MAG also gets a `genome_ani` warning that names its best hit, if any, because ANI could not show whether its species already has a genome. `dereplicate = "all"` keeps one per species overall, `"none"` keeps them all. No ANI species line is established for eukaryotes, so the groups are also reported at the lines in `derep_report_ani` (default 98%, the line Delmont et al. 2022 used for Tara Oceans eukaryotic MAGs): the `derep_report` column of `mags.tsv` lists, for each line, the other MAGs in the same group, and SUMMARY.md gives the number of groups at each line. Selection still uses `derep_min_ani`. Without `genome_ani` only MAGs matching the same published genome are grouped, and each MAG gets a warning.

**Which archive.** NCBI's MAG rules ask for at least 90% completeness and 100,000 bp, so only HQ-like MAGs are marked ready for NCBI. ENA takes MIMAG medium quality (≥ 50% complete, < 10% contamination). An MQ MAG is therefore in the ENA files only.

### 2. Read the results

| File | Contents |
|---|---|
| `SUMMARY.md` | Counts, why bins were left out, held bins, blocking problems, and what is still to do |
| `mags.tsv` | One row per MAG: status and why, `ncbi` / `ena` (yes, or what blocks it), `todo`, quality, size, N50, coverage, names, metadata and where each value came from (`provenance`) |
| `checks.tsv` | Every check per MAG and archive: PASS, WARN (to do before upload) or FAIL (blocks that archive) |
| `isolates.tsv` | Isolate names. Kept between runs, so ALGMAG0001 stays the same genome. Never edit or delete this file once anything is submitted. `nuclear_sha1` records the contigs each name was given to: if a job is run again and its bin holds other contigs, the `bin_changed` check blocks it until you have looked and cleared that cell |
| `overrides.tsv` | Your corrections, one row per MAG (written once, then only read): `status`, `organism_ncbi`, `organism_ena`, `ena_taxid`, and any metadata field |
| `contig_map.tsv` | New contig name → original contig, file, organelle location, and whether it is in each archive's FASTA |

The checks:

| Check | What it tests |
|---|---|
| FASTA | Only IUPAC letters; contigs under 200 bp dropped (NCBI); leading and trailing Ns trimmed; all-N contigs dropped; repeated names and identical sequences reported; more than 5% N flagged; total at least 100,000 bp |
| Quality | Completeness and contamination against each archive's floor; euk_qc chimera result; genome ANI present (so a species with a published genome is not deposited as new) and not borderline |
| Metadata | Collection date, place, coordinates, isolation source and the three environment terms present; dates and coordinates in a format both archives accept; values only suggested from the habitat are flagged for a look; co-assembly runs that disagree are flagged |
| Metagenome | The `metagenome_source` is one of the metagenome taxa ENA accepts (list from EMBL-EBI's genome_uploader). Host datasets map to the host's metagenome (Paramecium → ciliate metagenome, Cassiopea → jellyfish metagenome, Acropora → coral metagenome, sponges → sponge metagenome) |
| Names | An organism name exists; NCBI's name not yet confirmed; ENA taxid not yet known |
| Coverage | Nuclear depth from euk_qc (ENA's manifest needs it) |

Missing metadata is not invented. An empty mandatory field goes out as `missing` (NCBI) or `missing: third party data` (ENA), the archives' own terms, and is listed as a WARN until you fill it.

### 3. Names

Neither archive accepts a name on trust.

- **NCBI**: email `ncbi\taxonomy_request.tsv` (isolate, proposed name, lineage, the 18S and ANI evidence) to genomes@ncbi.nlm.nih.gov, as NCBI's MAG instructions ask. Put the names they send back in `overrides.tsv` (`organism_ncbi`) and build again.
- **ENA**: each MAG needs a taxon at species rank or below, usually an environmental one such as *uncultured Chlorella sp.* (proposed in `organism_ena_proposed`). Look it up in ENA's taxonomy, or request it from ENA when it does not exist, and put the taxid in `overrides.tsv` (`ena_taxid`). genome_uploader can also look names up itself.

Proposed names come from the genome ANI (a species name when the bin is ≥ 95% to a published genome), else the 18S genus (*Genus* sp.), else the plastid marker, else the lowest named rank.

### 4. Before uploading: third-party data

Every pilot genome is assembled from someone else's public reads. NCBI's MAG instructions do not cover this case; ENA asks third-party MAGs to go in as **Third Party Annotation (TPA)** and to contact its helpdesk first. NCBI's TPA records need a peer-reviewed publication. So before the first upload:

1. Email NCBI (genomes@ncbi.nlm.nih.gov) and ENA (the Webin helpdesk) describing the project: eukaryotic algal MAGs from public SRA metagenomes, with the run accessions in `derived_from`. Ask whether they want TPA, and whether they need the publication first.
2. Register your own BioProject (NCBI) or study (ENA), and put the accession in submission.toml.

The ENA files are written for TPA (`third_party = true`: TPA in the manifests and sample descriptions). Set it to `false` only if ENA says so.

### 5. Upload (by hand)

**NCBI** (Submission Portal, https://submit.ncbi.nlm.nih.gov):

1. BioSample: batch submission with the package **MIMAG Metagenome-assembled genome** (`MIMAG.6.0`, no environmental package), using `ncbi\biosample_MIMAG.6.0.tsv`. Its columns are NCBI's attribute names; the quality columns (`assembly_qual`, `compl_score`, …) are the MIxS names and are accepted as extra attributes. Up to 1,000 rows per file.
2. Genome: batch genome submission, one FASTA per BioSample, from `ncbi\fasta\` (`<isolate>.fsa`). The headers carry `[SRA=…]` with the source runs, and organelle contigs carry `[location=chloroplast]` or `[location=mitochondrion]` (`[topology=circular]` for a closed circle). `ncbi\genomes.tsv` has the per-genome values the portal asks for (assembly method and version, coverage, sequencing technology); copy them into the portal's current batch template. Up to 400 genomes per batch.

**ENA**, either way:

- **genome_uploader** (EMBL-EBI's tool for exactly this): `ena\genome_uploader.tsv` is its `--genome_info` table and `ena\chromosome_info.tsv` its `--chromosome-info`. It registers the MAG samples itself, reading the source run's metadata from ENA, and writes the manifests: `genome_upload -u <study> --genome_info genome_uploader.tsv --chromosome-info chromosome_info.tsv --mags --tpa` (test first without `--live`). `NCBI_lineage` holds the taxid from overrides.tsv when set, else the PR2 lineage.
- **By hand**: register the samples with `ena\samples_ERC000047.tsv` (checklist ERC000047, GSC MIMAGS) in the Webin portal, then validate and submit each genome with Webin-CLI and `ena\manifests\<isolate>.manifest` (`-context genome -validate` first, then `-submit`). The manifest names the sample by its alias (the isolate); FASTA and chromosome list are gzipped as ENA requires. The sample sheet's `assembly quality` takes one of the checklist's fixed values: MIMAG's high-quality text for an HQ MAG and its medium-quality text for an MQ MAG. ENA accepts no other wording, so the HQ text keeps MIMAG's bacterial rRNA and tRNA phrase.

ENA can only label organelles that are complete: a closed plastid or mitochondrial circle (a header tag such as `circular=true`, or a contig id ending in `_circ`, as the assembly solver names its circles) goes in as a chromosome (`PT` / `MT`, location Chloroplast / Mitochondrion) through the chromosome list. Organelle contigs that are not closed circles are left out of the ENA FASTA (and kept, labelled, in the NCBI one); `contig_map.tsv` shows which.

## Not done here, on purpose

- No submission, upload or account step of any kind.
- No contamination screen beyond euk_qc's: NCBI runs its own (FCS-GX) on every genome and may ask for contigs to be removed.
- No annotation: NCBI has no public eukaryotic annotation pipeline, and both archives take unannotated MAGs.

## Tests

```
pip install pytest
python -m pytest
```

34 tests, about 20 seconds, on a synthetic pilot written with pilot_runner's and euk_qc's own column lists (so a renamed column there breaks a test here): which bins are taken, held and left out and why; NCBI-only versus ENA-only by completeness; the NCBI BioSample table, FASTA headers, organelle labels and taxonomy request; the ENA FASTA, manifest, chromosome list, genome_uploader table and sample sheet; the solver's `_circ` circles; the fixed checklist assembly-quality values; a bin the report raised to HQ by its placement 18S submitted at euk_qc's MQ, and an older report without `qc_tier`; isolate names staying the same when the pilot grows; overrides; blocking values (bad coordinates, a genome under 100 kb); dereplication with the real genome_ani by habitat, across habitats and off, and without genome_ani; a mostly short-contig MAG not pairing from its own search; a co-assembly, and one mixing habitats; a metagenome fixed in overrides.tsv; files of a MAG no longer taken removed on rebuild; dereplication keeping the copy an archive accepts; the dereplication report at 95% and 98%; the ENA size floor without organelle fragments; command-line paths; the dry run and exit codes; FASTA cleaning; date and coordinate formats; metagenome names; proposed names; and `fetch-metadata` against a stand-in E-utilities server, keeping hand edits. CI runs them on Windows and Linux.

## Sources for the rules

- NCBI WGS FAQ, MAG section: https://www.ncbi.nlm.nih.gov/genbank/wgsfaq/ (≥ 90% complete, ≥ 100,000 nt, isolate names, taxonomy by email, `derived_from` with SRA runs, `[SRA=…]` in headers, batch sizes)
- NCBI BioSample MIMAG package: https://www.ncbi.nlm.nih.gov/biosample/docs/packages/MIMAG/
- NCBI metagenome guide (no sequences under 200 bp): https://www.ncbi.nlm.nih.gov/genbank/metagenome/
- ENA MAG guide: https://ena-docs.readthedocs.io/en/latest/submit/assembly/metagenome/mag.html (manifest fields, one MAG per species per biome, species-rank taxon, `sample derived from`)
- EMBL-EBI genome_uploader 3.1.1 (Apache-2.0): ERC000047 field names, assembly quality values, chromosome list format, the metagenome list in `src/mag_submit/data/metagenomes.txt`

Checked in December 2026. The archives change their templates; if a portal rejects a column, its current template wins.
