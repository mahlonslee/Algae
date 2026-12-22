# genome_ani: is an algal bin a species that already has a published genome?

Xu's novelty rule for genomes was genome-wide: a bin is a known species when it has at least 95% average nucleotide identity (ANI) with a reference genome over at least 25% of its length (aligned fraction, AF), measured with skani against GTDB and four other catalogs. This package applies the same rule to algal bins, against a catalog of published algal genomes, and runs on native Windows.

It complements the marker calls of `algae_markers` (PR 3, 18S, plastid 16S and rbcL against PR2). The two answer different questions:

| | Marker calls (algae_markers) | Genome ANI (genome_ani) |
|---|---|---|
| Compares | One gene with PR2's tens of thousands of species | The whole nuclear genome with the few thousand algal species that have a genome |
| Resolves | Genus and above well; species poorly (18S of sister species is often 99 to 100% identical) | Species: 95% ANI is the usual species line |
| A "new" call means | No close 18S or plastid sequence in PR2 | No published genome of this species; usually *not* new to science, because most algal species have never been sequenced |

So in the pilot report a genome ANI of 95% or more overrides a marker novelty call (the species has a genome, so it is known), and a bin with no close genome is reported as the **first genome of its species in the catalog**, which is worth having even when the 18S names a known species.

Pure Python standard library (3.10 or newer). No skani, aligner or Linux tool is needed.

## Why not skani itself

skani 0.4.0 ships Linux and macOS binaries only, and the plan keeps the pipeline on native Windows (`research/algae-adaptation-plan.md` section 6.2). genome_ani reproduces skani's two numbers, ANI over the shared part and the aligned fraction, with k-mers instead of alignment. It was checked against skani 0.4.0 on the cloud build machine (table below): ANI within 0.1 to 0.9 points of skani between 94 and 99.5% for even divergence and up to 1.2 points above it where divergence is uneven along the genome, AF within 1 to 3 points down to 92% ANI. Calls in that band are flagged.

## How it works

1. **Reference sketches.** Each catalog genome is sampled once: one 21-letter word (k-mer) in 200, chosen by hash so that the same word is sampled in every genome (FracMinHash; the same scheme as `host_filter`). Simple repeats are never sampled. A 100 Mb genome gives about 500,000 values, a 4 MB file.
2. **Index.** All sketches thinned to one word in 2,000 are merged into one sorted file, memory-mapped at search time. It tells in one pass which genomes share words with a bin.
3. **Search.** Each bin's contigs are cut into 10 kb windows and sampled the same way. The 10 genomes sharing the most words are compared window by window: a window is aligned to a genome when 3 or more of its about 50 sampled words are in it (about 87% identity or more; random sharing is negligible). AF = aligned window bp / assessed window bp. Windows with fewer than 10 sampled words (mostly contigs under about 2 kb) cannot be assessed. If assessed windows hold less than half of the bin's bp, the AF says nothing about the rest, so the bin gets no call (`not_assessed`, flag `low_assessed_fraction`); `assessed_pct` in `ani.tsv` shows the share. Each aligned window's identity is (share of its words found) ^ (1/21), the standard conversion from k-mer containment to identity (Mash, sourmash, skani's own screen), and ANI is their mean weighted by window length, as fastANI and skani average over fragments. (Pooling the words of all windows first would let the most similar regions dominate, because containment falls as identity to the 21st power: on a genome alternating 1% and 9% divergence that read 96.6 instead of 95.)
4. **Call**, per bin:

| Call | Meaning |
|---|---|
| `known_species` | ANI ≥ 95 with AF ≥ 25% to some catalog genome (Xu's rule) |
| `new_species` | A genome shares ≥ 25% of the bin, but below 95% ANI: a related species (usually the same genus) has a genome, this one does not |
| `no_close_genome` | No catalog genome shares a quarter of the bin at about 87% identity or more: no genome of this species or a close relative |
| `not_assessed` | Too little sequence (under 100 sampled words, about 20 kb), or less than 50% of the bin's bp in assessable windows (mostly short contigs; flag `low_assessed_fraction`). The best hit is still listed. |

A few assemblies carry the wrong species name at NCBI. `misnamed_assemblies.tsv` (packaged) lists them with the right name and the evidence, such as GCA_019702425.1, filed as *Pelagococcus subviridis* but 99.96% identical to *Micromonas pusilla* CCMP1545. The right name is used in every search, also with sketches made earlier, and `best_ref_ncbi_flag` says `misnamed at NCBI as ...`.

`unchecked_assemblies_in_genus` marks a `new_species` or `no_close_genome` call in a genus where NCBI has assemblies that the database leaves out (the column `genus_not_compared` counts them, such as `Micromonas:34`). One species name can cover several species, so the call stands only after the bin has been compared with those assemblies too.

Flags: `ani_near_cutoff` (best ANI from 94 to 96.5, where the k-mer estimate and skani can fall on different sides of 95; see the comparison below), `partial_match_at_species_level` (95% or more, but over less than 25% of the bin: a shared fragment, contamination, a chimera, or a fragmentary reference), `two_species_at_95` (two different named species both at 95% or more: a taxonomy problem in the references), `low_assessed_fraction` (under 50% of the bin assessed; the call is `not_assessed`).

In the pilot, the input is each bin's **cleaned nuclear contigs** (`<bin>.nuclear.fa` from euk_qc): bacterial, host and organelle contigs are removed first, so a conserved plastid cannot make an unknown alga look known.

## Comparison with skani 0.4.0

`scripts/compare_skani.py` (Linux, skani on PATH) builds a 4 Mb reference with 20% interspersed repeats and 45% GC, mutates it at a known rate (all substitutions, or 15% of events as 1 to 3 bp indels), cuts the result into 2 to 40 kb contigs, and runs both tools:

| Divergence (indels 15%) | genome_ani ANI / AF | skani ANI / AF | genome_ani call |
|---|---|---|---|
| 0.5% | 99.49 / 100 | 99.34 / 100 | known_species |
| 1% | 98.96 / 100 | 98.83 / 99.6 | known_species |
| 2% | 97.94 / 100 | 97.55 / 99.2 | known_species |
| 3% | 96.93 / 100 | 96.33 / 98.8 | known_species |
| 4% | 95.97 / 99.9 | 95.09 / 98.1 | known_species (flagged) |
| 5% | 94.94 / 99.9 | 94.28 / 97.7 | new_species (flagged) |
| 6% | 93.88 / 99.9 | 93.22 / 96.8 | new_species |
| 8% | 92.03 / 98.2 | 91.33 / 92.1 | new_species |
| 10% | 90.01 / 90.5 | 89.53 / 82.9 | new_species |
| 15% | 87.99 / 25.4 | 83.26 / 31.9 | new_species |
| 2%, 15% of the genome shared | 97.92 / 15.0 | no result | no_close_genome |
| 2%, 25% shared | 97.95 / 25.1 | 97.62 / 24.8 | known_species |
| 2%, 35% shared | 98.03 / 35.0 | 97.58 / 34.7 | known_species |
| 2%, 60% shared | 97.98 / 60.0 | 97.58 / 59.6 | known_species |
| 20 kb blocks alternating 1% and 9% (mean 5%) | 95.52 / 98.9 | 94.83 / 94.2 | known_species, flagged |
| blocks 2% and 8% (mean 5%) | 95.19 / 99.6 | 94.51 / 95.7 | known_species, flagged |
| blocks 0.5% and 12% (mean 6.25%) | 95.67 / 90.1 | 94.52 / 84.6 | known_species, flagged |
| blocks 1% and 6% (mean 3.5%) | 96.66 / 100 | 96.04 / 98.0 | known_species |

With substitutions only the picture is the same (genome_ani 94.87 at 5%, skani 94.16). genome_ani tracks the true substitution rate closely where divergence is even; skani reads 0.1 to 0.9 points lower in this range. Where divergence alternates between conserved and fast regions, as it does between real sister species, both tools read high (the most divergent windows drop out), genome_ani by up to 1.2 points more than skani. **Near the cut-off genome_ani is the more generous of the two**: a bin at 95.0 to 96.5 here could fall just under 95 with skani. That is why calls from 94 to 96.5 are flagged (and in the pilot report such a call does not overrule a marker novelty call), and why a novelty claim close to the line deserves an alignment-based check (skani or FastANI on a Linux machine, or BLAST over the shared regions) before publication. Below about 90% ANI the k-mer estimate is rough (only the closest windows count), but every call there is already "not the same species". These are synthetic genomes; the first real check is the four positive controls, whose own reference genomes are in the catalog and should come out `known_species` at 99% or more.

## Use on the PC

```
set PYTHONPATH=C:\LLM Projects\Algae_ID\genome_ani\src        (or: pip install -e genome_ani)

python -m genome_ani catalog --db D:\Algae_Data\db\genome_ani
python -m genome_ani extend  --db D:\Algae_Data\db\genome_ani
python -m genome_ani fetch   --db D:\Algae_Data\db\genome_ani --threads 16 --downloads 3 --download-dir X:\genome_ani_downloads
python -m genome_ani info    --db D:\Algae_Data\db\genome_ani
python -m genome_ani search  --db D:\Algae_Data\db\genome_ani --bins bins\ --out ani_out --threads 8
```

**`catalog`** asks the NCBI Datasets API (no `datasets.exe` needed; Python's own HTTP client) for every genome assembly under the photosynthetic eukaryote groups: Chlorophyta, Prasinodermophyta, the streptophyte algae classes (Zygnematophyceae, Charophyceae, Coleochaetophyceae, Klebsormidiophyceae, Chlorokybophyceae, Mesostigmatophyceae), Rhodophyta, Glaucocystophyceae, Bacillariophyta, Eustigmatophyceae, the rest of Ochrophyta, Haptophyta, Cryptophyceae, Dinophyceae, Euglenida and Chlorarachniophyceae. It keeps one assembly per species: RefSeq reference or representative first, then the most complete level, then the longest contig N50. Unnamed isolates (*Chlorella* sp. A99) are each kept. Eukaryotic MAGs deposited in GenBank are included. It writes `catalog.tsv` (the chosen genomes, with size), `catalog_all.tsv` (every assembly, and why it was not chosen) and `catalog.json` (totals per group), and prints the total size before anything is downloaded. Options: `--add-taxon Ciliophora` to add a group (for example heterotrophic protists, which also turn up as eukaryotic bins), `--taxon` to replace the list, `--all-assemblies`, `--exclude-atypical`, `--max-genome-gb` (default 10, which leaves out the giant dinoflagellate assemblies), `--api-key` (or the `NCBI_API_KEY` variable; a free NCBI key allows more requests a second).

**`extend`** adds listed assemblies to `catalog.tsv` on top of the one per species name. It exists for the Cyanidiales, the hot-spring red algae, where NCBI's species names hide several species: the assemblies named *Galdieria sulphuraria* alone fall into five groups at 95% ANI, and some assemblies carry the wrong genus. With one assembly per name, a bin of for example *G. sulphuraria* 5572 would be called "no close genome" although its genome is published. The packaged list (`src/genome_ani/data/cyanidiales_95ani_reps.tsv`) names one representative for each of the 10 groups, taken from a skani comparison of all 28 Cyanidiophyceae assemblies at NCBI (every pair within a group at 95.9% ANI or more, every other pair at 83.2% or less), with a corrected organism name for each. An assembly already in the catalog (the same accession, another version of it, or its RefSeq or GenBank copy) is skipped and keeps the name it has, because its sketch already carries that name. The others are taken from `catalog_all.tsv`, and NCBI is asked, in one request, only for accessions that are in neither file. Added rows are marked `yes: extend (95% ANI group N)` in the `chosen` column of both files. Run `fetch` afterwards; it downloads only the added genomes. Running `extend` twice adds nothing. `catalog` writes a new `catalog.tsv`, so run `extend` again after it, or use `catalog --extend default`. `--accessions FILE` (repeatable) gives your own list: a TSV with a column `accession` and optionally `organism`, `ani_group` and `note`; lines starting with `#` are skipped. `--group` sets the group of assemblies that are not in `catalog_all.tsv` (default Rhodophyta). `--accessions named-species` (or `catalog --extend named-species`) gives a second packaged list, `named_species_95ani_reps.tsv`: 39 assemblies for 27 other names that cover more than one 95% ANI group, such as *Micromonas commoda* (six groups) and *Chlorella sorokiniana* (eight).

**`fetch`** downloads each chosen genome (genomic FASTA only, as NCBI's zip), sketches it straight from the zip and deletes the zip, several at a time. Stop it at any point (Ctrl+C, restart, Wi-Fi drop) and run it again: genomes already sketched are skipped, and the ones that failed (listed in `fetch_failures.tsv`) are tried again. It rebuilds the index at the end. `--keep-downloads FOLDER` keeps the zips; `--download-dir FOLDER` puts them in a scratch folder (on the PC, X:) and still deletes each once sketched; `--limit N` fetches only N now. Sketching takes about 0.35 GB of RAM per Gb of genome, so `--max-sketch-gb` (default 15, about 5 GB of RAM) caps how much genome is sketched at once; a genome bigger than that is sketched alone. If a sketching process dies (out of memory), that genome and the ones running beside it are listed as failed and the rest carry on; `fetch_failures.tsv` is written as it goes.

**`add`** sketches local FASTA files, one genome per file, for genomes that are not in NCBI: JGI PhycoCosm assemblies (downloaded by hand after a free JGI sign-in), the Tara Oceans eukaryotic MAGs of Delmont et al. 2022 and Alexander et al. 2023, EukProt genomes, and Xu's 997 once released. `--table` gives each file an id, organism, group and source (TSV with columns `path`, `id`, `organism`, `group`, `source`); otherwise the file name is the id. Use ids that do not clash with NCBI accessions.

**`index`** rebuilds the index by hand (`fetch` and `add` do it themselves). A rebuild writes new index files and switches to them in one step, so a search running meanwhile (the pilot's place step while `fetch` adds genomes) reads either the old or the new index, never a mix. All genomes must be sketched with the same k and scale; the index refuses a mix. `info` prints genomes and Gb per group.

**`search`** writes, to `--out`:

| File | Contents |
|---|---|
| `ani.tsv` | One row per bin: `call`, best genome's `ani`, `af_query` (% of the bin's assessed bp), `assessed_pct` (% of the bin's bp in assessable windows), `af_ref` (% of the reference), `best_ref`, `best_organism`, `best_group`, the second-best genome, how many genomes were hit, `flags`, and `best_ref_ncbi_flag`: NCBI's atypical warnings for the best genome (such as `contaminated`), or `atypical` when the catalog was built before the reasons were recorded. A `known_species` call against a flagged genome deserves a second look. `ani_hits.tsv` has the same as `ncbi_flag` |
| `ani_hits.tsv` | Every genome compared in detail, per bin, with ANI, AF, windows and shared words |
| `params.json` | Cut-offs, window, database size and date |

Options: `--min-ani` (95), `--min-af` (25), `--min-assessed-pct` (50), `--window` (10,000), `--candidates` (10).

In the pilot runner this runs inside the `place` step once `[ani] db` is set, and `python -m pilot_runner ani --config pilot.toml` fills it in for jobs that finished before the catalog existed (see `pilot_runner/README.md`).

## Sizes and times

Measured on the cloud build machine (one process hashes about 4.5 Mbp a second; the PC's cores should be similar or faster):

| What | Size or time |
|---|---|
| Sketch of a genome | about 1/25 of its size in bp, in bytes: 4 MB per 100 Mb |
| Sketching | about 22 s per 100 Mb per process; 100 Gb of genomes is about 45 minutes on 16 processes |
| Download | NCBI zips are about a third of the genome size: 100 Gb of genomes is about 30 GB over Wi-Fi, 20 to 50 minutes at 10 to 30 MB/s. Nothing is kept after sketching unless asked |
| Index | about 0.6 GB per 100 Gb of genomes; merging 15 million values took 13 s |
| Search | about 11 s per 50 Mb bin for sampling, then well under a second per bin for the comparison (measured against 300 genomes) |

How many genomes the catalog holds is not known until `catalog` runs (NCBI could not be reached from the build machine); it prints the count and total size per group. Expect a few thousand assemblies and one to two thousand species.

## Second opinion from skani (`skani-check`)

Near the 95% line this package reads 1 to 2 points above skani on real sister species (the 22 Dec 2026 tool trial: 7 of 300 blind-test calls were `known_species` here and new by skani, all flagged `ani_near_cutoff`). `skani-check` re-measures such bins with pyskani, skani's alignment-based ANI as a Python package (`pip install pyskani`; it has Linux, macOS and Windows wheels). It is the only command that needs a third-party package.

    python -m genome_ani skani-check --ani-dir out --bins bins\ --genomes-dir X:\ani_genomes

It reads `ani.tsv` and `ani_hits.tsv` from a `search` output folder, takes the bins carrying `ani_near_cutoff` (`--flags` for others, `--all` for every bin with a hit), and compares each with its best reference and up to two more within 3 points under the line (`--max-refs`). Reference sequence is needed, not sketches: NCBI references are downloaded into `--genomes-dir` once and kept there (`--no-download` uses only what is there); a genome added with `add` is found there as `<id>.fa` (or `.fna`, `.fasta`, `.gz`, `.zip`). It writes `skani_check.tsv` (per bin: genome_ani's call and ANI, skani's best ANI and AF, and a flag) and `skani_check_hits.tsv` (per reference). Flags: `skani_agrees`, `skani_says_new` (here known species, skani under 95% or under 25% of the bin), `skani_says_known` (the reverse) and `skani_unchecked` (no reference sequence, or pyskani missing). **`ani.tsv` is not changed**: the calls stay genome_ani's, and the flag is for review.

## Tests

```
cd genome_ani
python -m pytest
```

27 tests, about 17 seconds. Fourteen use synthetic genomes with known divergence: sketch format round trip, the same sketch from plain, gzipped and NCBI-zip FASTA (and the zip closed afterwards, which Windows needs), truncated files; window cutting; ANI within 0.6 points of the truth at 1, 3, 5 and 8% divergence and the right calls; uneven divergence (1% and 9% blocks) estimated near the true 95 and flagged; a bin sharing 40% of a genome (known species, AF 40) and one sharing 10% (not the same species, flagged); a bin whose matching part is in long contigs and whose unrelated rest is in short unassessable ones, and a bin of 1-2 kb pieces of a reference (both `not_assessed`, not a definite call); an unrelated bin and a tiny one; changed cut-offs changing calls; parallel equal to serial; an index of 12 genomes returning the right genome numbers, finding four related genomes and flagging two species at 95%; a rebuild while a search holds the old index (names still right, old files cleaned up); mixed k, mixed scale, duplicate ids and a stale index refused; the command line. Six cover the NCBI part against a stand-in server that answers like the Datasets API: paging, camelCase and snake_case answers, one assembly per species (chromosome level over contigs, RefSeq over its GenBank copy, unnamed isolates kept, oversize skipped), a diatom keeping its more specific group, unknown and ambiguous taxa (404 and 400) reported; download, sketch (under a RAM budget smaller than one genome), index and search end to end, a download that keeps failing reported and retried on the next run without fetching the others again; a corrupt leftover zip downloaded again; local genomes added with and without a table. Seven cover `extend`, against the same stand-in server and small catalog files: the packaged list (10 rows, comment lines skipped); an assembly already in the catalog by the same accession, another version or its RefSeq copy (nothing renamed, nothing written, no request); assemblies added from `catalog_all.tsv` without any request; one request for all the rest together, an unknown accession reported, and a second run adding nothing; a missing catalog or list; the packaged list against a catalog without `catalog_all.tsv`; and `fetch` afterwards downloading only the added genomes, with the corrected name in the sketch. CI runs them on Windows and Linux.

## Not validated yet

- Not run on real algal genomes: NCBI is blocked from the build machine. The positive controls are the first real check (their reference genomes are in the catalog: *Phaeodactylum tricornutum*, *Nannochloropsis*/*Microchloropsis*, *Chlamydomonas reinhardtii*, *Chlorella variabilis*).
- The NCBI request and response shapes follow the Datasets v2 API documentation and the field names in NCBI's own Python package; the first `catalog` run on the PC confirms them. If NCBI answers in a way the script does not expect, it stops with the URL and status rather than writing a partial catalog.
- Real algal genomes have more repeats and more uneven divergence than the synthetic ones. Highly repetitive bins (dinoflagellates) may show lower AF than skani would give.
- Polyploid and highly heterozygous references (some diatoms) carry two haplotypes; a bin matching either counts, which is the right behaviour for a species test.
