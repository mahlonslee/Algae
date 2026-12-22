# algae_markers: put new algal genomes on the tree with 18S and rbcL

This is the marker-gene step from the adaptation plan (`research/algae-adaptation-plan.md`, section 3.4). For every genome bin it:

1. **Finds the marker genes**: nuclear 18S rRNA, plastid 16S rRNA and plastid rbcL. It also reports, without placing them, mitochondrial 16S, bacterial 16S and bacterial or cyanobacterial rbcL. These are evidence of contamination or of an organelle sitting in the wrong bin.
2. **Names each marker** by BLAST against a large reference set (PR2 for 18S and plastid 16S, GenBank for rbcL). It then makes a **novelty call** from the identity to the closest reference: known species, new species candidate, new genus candidate, and so on.
3. **Places it on a tree**. MAFFT adds the query and its closest references to a fixed backbone alignment (one sequence per class), FastTree or IQ-TREE builds the tree, and the result is the query's sister group and its support.
4. **Summarises each bin**: nuclear identity, plastid identity, whether there is evidence of photosynthesis, and flags for anything that needs a human look.

It is a standalone Python package with no Python dependencies, and it runs on native Windows and on Linux. The heavy lifting is done by BLAST+, MAFFT and FastTree, all of which have official Windows builds. A run over a few bins needs well under 1 GB of RAM.

## Installing the tools

| Tool | Windows | Linux (Ubuntu) |
|---|---|---|
| Python 3.10 or newer | python.org installer | `apt install python3` |
| BLAST+ (blastn, tblastn, makeblastdb) | NCBI's `ncbi-blast-*-x64-win64.tar.gz` from ftp.ncbi.nlm.nih.gov/blast/executables/LATEST | `apt install ncbi-blast+` |
| MAFFT | "Windows all-in-one" package from mafft.cbrc.jp (provides `mafft.bat`) | `apt install mafft` |
| FastTree | `FastTree.exe` from microbesonline.org/fasttree | `apt install fasttree` |
| IQ-TREE 2 or 3 (optional, slower and better support values) | Windows zip from iqtree.github.io | `apt install iqtree` |

Put the programs in one folder **whose path has no spaces**, for example `C:\bio\bin`, then either add it to PATH or pass `--tool-dir C:\bio\bin`. MAFFT's `.bat` launcher in particular breaks under paths with spaces. Data and output folders can have spaces. BLAST cannot handle those, so the package runs every BLAST step in a scratch folder without spaces: the system temp folder, or `ALGAE_MARKERS_SCRATCH` if your Windows user name contains a space.

```
cd marker_placement
python -m pip install -e .
python -m algae_markers check
```

`check` lists each tool and where it was found.

## Building the references (once)

**18S and plastid 16S from PR2.** Download `pr2_version_5.1.1_SSU_taxo_long.fasta.gz` (about 60 MB) from the PR2 releases on GitHub (github.com/pr2database/pr2database/releases). Then:

```
python -m algae_markers build-ref --pr2 pr2_version_5.1.1_SSU_taxo_long.fasta.gz --out refs --threads 8
```

This takes about 2.5 minutes, most of it the one-off backbone alignment, and gives 134,157 nuclear 18S references with a 235-class backbone, and 5,757 plastid 16S references with a 49-class backbone. It uses about 330 MB of disk.

**rbcL from GenBank.** There is no curated pan-algal rbcL set like PR2, so this command builds one. It takes every GenBank record with an rbcL gene in the algal groups (green, red and glaucophyte algae, stramenopiles, haptophytes, cryptophytes, euglenids, chlorarachniophytes, dinoflagellates and charophytes; land plants are excluded), keeps only the rbcL coding sequence, and attaches each record's lineage from NCBI Taxonomy:

```
python -m algae_markers build-rbcl-ncbi --email you@example.org --out refs --threads 8
```

NCBI requires a contact e-mail. An NCBI API key (`--api-key`) makes it about three times faster. `--max-records 2000` gives a quick trial. This command could not be run from the cloud machine this was written on, because NCBI is blocked there. Its parsing is tested against offline copies of NCBI's formats, so the first real run is worth watching.

**Any other marker set**, such as a curated diatom rbcL set or your own sequences, can be built from a FASTA whose headers read `id lineage;on;nine;ranks`:

```
python -m algae_markers build-ref-fasta --marker rbcL --fasta my_rbcl.fasta --out refs
```

Use `--exclude TaxonName ...` with any build command to leave taxa out. This is how the leave-one-genus-out checks below were run.

## Running it

```
python -m algae_markers run "C:\LLM Projects\Algae_ID\bins" --refs refs --out placement_out --threads 8
```

The bins can be given as a folder or as individual `.fa/.fasta/.fna` files, gzipped or not. Organelle bins can go in alongside nuclear bins. Use `--tree iqtree` for ultrafast-bootstrap support, or `--tree none` to name markers without building trees. `python -m algae_markers extract bins --out x` finds the markers without needing any references.

Outputs:

| File | What is in it |
|---|---|
| `bins.tsv` | One row per bin: nuclear and plastid lineage, novelty, best identity, photosynthesis evidence, flags. The plastid call comes from rbcL when an rbcL locus found a reference hit, otherwise from plastid 16S |
| `placements.tsv` | One row per placed marker: best hit and identity, best-hit lineage, novelty, tree lineage, support, nearest references, flags |
| `loci.tsv`, `loci.fasta` | Every marker found: position, strand, kind, the competing kind, seed coverage, introns removed, partial or not |
| `trees/*.nwk` | One tree per marker, leaves named `accession|species`, the query as `QUERY` |
| `report.json` | All of the above |

### Flags

| Flag | Meaning |
|---|---|
| `nuclear_plastid_disagree` | The 18S class and the plastid class differ. Possible causes: a mixed bin, an organelle binned with the wrong nucleus, or a kleptoplast |
| `multiple_18S_lineages` | Two 18S copies in one bin disagree at class level, so the bin is probably two organisms |
| `host_animal`, `host_land_plant`, `host_fungus` | The 18S is Metazoa, Embryophyceae or Fungi (the host veto in plan section 3.3) |
| `no_plastid_marker` | There is an 18S but no plastid marker. This could be a heterotroph, or the plastid could be in its own bin (plan 3.3, item 5) |
| `marker_novelty_disagree` | Nuclear and plastid novelty calls are two or more steps apart. This often reflects reference gaps rather than biology |
| `<marker>_best_hit_unnamed` | The closest reference is an unnamed environmental sequence (`*_sp.`, `*_X`). The lineage has been seen before but never named, and probably never genome-sequenced |
| `<marker>_tree_disagrees_with_best_hit` | The tree placement contradicts the BLAST naming. Look at the tree |
| `<marker>_minority_tied_hits_overruled` | The hits are near-identical (99.5% or more) and at least 90% of the tied hits agree on a named genus, but a few tied references disagree (synonyms or mislabelled records, as with *Phaeodactylum*'s old name *Nitzschia closterium* f. *minutissima*). The lineage follows the majority; check those references if the name matters |
| `<marker>_possible_chimera` | The locus looks like two known genes joined by the assembler: one reference fits the left part, a reference of another genus the right part, and together they explain it far better than any single one. The low identity is then not evidence of a new lineage. `chimera_parents` and `chimera_breakpoint` in `placements.tsv` say which and where |
| `<marker>_closer_partial_reference` | A reference too short to count as the best hit (under 70% of the query) matches at 97% or more over at least 300 bases, and beats the best hit there by 3 points or more. The species is probably known, but only from a partial record (`closer_partial_ref`) |
| `<marker>_weak_tree_support` | Support for the query and its sister group is below 0.7, while the query is not identical to its neighbours |

## How it works, and why

**Extraction** (`extract.py`). The bin is searched with a seed panel shipped in `src/algae_markers/data/` (regenerated by `scripts/make_seeds.py`). The panel holds 222 nuclear 18S, 48 plastid 16S, 31 mitochondrial 16S and 85 bacterial 16S sequences from PR2, one per class, plus 35 RbcL proteins from Swiss-Prot. The RbcL set covers green and red plastid forms, cyanobacteria, proteobacteria, the dinoflagellate form II and archaea. All the seed kinds compete for each locus, and the best collinear chain of hits wins. That stops a plastid 16S from being called a bacterium, and the reverse. Where the contig has much more sequence between two hits than the seed does, the extra is treated as an intron and cut out. Group I introns are common in algal 18S. The gene ends are extended by the unaligned part of the seed. A locus that reaches a contig end, or covers less than 80% of its seed, is marked partial.

**Naming and novelty** (`place.py`). The lineage is the lowest common ancestor of all hits within 0.5% of the best identity. It is then cut back to the finest rank the best identity supports, so near-identical 18S across sister genera gives a family-level name, as it should. One exception: when the best identity is at least 99.5% and at least 90% of the tied hits agree down to a *named* genus (not a placeholder such as `Dinophyceae_XXX`), that majority lineage is used, because a few synonym or mislabelled references would otherwise cut a known alga back to its subdivision. `--tie-consensus 1.0` turns this off. On 376 held-out calibration species (1,120 leave-out tests) it named 19 more genera correctly and 2 wrongly, both sister genera whose 18S is identical (*Reticulofenestra* called *Gephyrocapsa*, *Microchloropsis* called *Nannochloropsis*). It never fired when the query's genus was absent from the references. Without the 99.5% gate it made 14 wrong names. Only hits covering at least 70% of the query count, which keeps short V4 clones from producing inflated identities.

**Low identities that are not new lineages** (`mosaic.py`). Every locus that is not called a known species is checked for the two artefacts behind the last two flags above. Overlapping 300-base windows are searched, the best references of each window become candidate parents, and the whole locus is aligned to all of them. In tests on real PR2 and GenBank sequences, 117 of 122 made-up joins of two genera gained at least the 2.5 points the flag needs, and none of 136 intact sequences with their genus hidden did. The cut-off was chosen on those same tests. The flags change no novelty call. A chimera with a parent that has no close reference, or whose parents only have partial records, is missed. `--no-mosaic-check` turns the check off.

**Novelty thresholds (calibrated).** The novelty call comes from the percent identity to the closest reference. The 18S and plastid 16S cut-offs were measured against PR2 5.1.1 by leave-one-taxon-out tests: 1,174 algal species for 18S and 487 for plastid 16S. Each species was searched with its own record, species, genus, family, order and class hidden in turn. `calibration/README.md` has the method and every result. The marker-wide values are:

| Marker | species | genus | family | order | class |
|---|---|---|---|---|---|
| 18S | 98.6 | 95.2 | 84.8 | 82.8 | 76.0 |
| plastid 16S | 97.4 | 91.5 | 83.3 | 80.6 | 80.5 |
| rbcL (not yet calibrated) | 98.5 | 95.0 | 90.0 | 87.0 | 83.0 |

Lineages with enough reference data have their own values, chosen from the lineage of the best hit. For 18S these are green algae, charophytes, red algae, diatoms, other ochrophytes, haptophytes, cryptophytes, dinoflagellates and euglenids. For plastid 16S they are green algae, red algae, diatoms and euglenids. Euglenid 18S, for example, needs a genus cut-off of 81.2%, and green-algal 18S needs 98.3%. A marker-wide species or genus cut-off from a `--thresholds` file is never used below the lowest per-lineage one (`floor_marker_wide`). The marker-wide family to class values are low because they cover every lineage at once; most lineages have their own. The lineages are listed in `ALGAL_GROUPS` and the values in `DEFAULT_GROUP_THRESHOLDS` in `taxonomy.py`.

Each cut-off is set so that 90% of tests whose closest relative shares exactly that rank are at or above it. A "new genus" call is therefore wrong about 10% of the time when the closest relative is a congener. On genera held out of the fit, 18S identity gets the exact novelty rank right 34% of the time (28% with the old rules of thumb), comes within one step 66% of the time (65%), and is two or more steps too novel 4% of the time (6%). It misses slightly more new genera, 43% against 40%. Treat the call as a candidate rank, to be read with the tree placement and the other marker. `calibration/thresholds_balanced.json` is the alternative that weighs false and missed novelty equally. It gets the exact rank right 43% of the time, but roughly doubles wrong new-genus claims, to 21%. For plastid 16S the calibrated cut-offs cut wrong new-genus claims from 38% to 8%, but the exact call drops from 31% to 20% and 55% of new genera are missed (18% before), so let the 18S call lead and treat plastid novelty as confirmation.

Reference folders built with the package defaults always follow the current defaults, so a recalibration applies without rebuilding. To use other values, pass a JSON in the format of `calibration/thresholds.json` to any build command with `--thresholds`. To measure them again, for example for rbcL once its reference exists:

```
python -m algae_markers calibrate --refs refs --marker rbcL --out calib --threads 8
```

This writes `calib/thresholds.json` and a full report. `--objective balanced` and `--keep 0.95` change the trade-off, and `--reuse-trials` refits in seconds without searching again.

**Tree placement.** pplacer and EPA-ng are the usual tools for placing sequences on a fixed tree, but neither has a native Windows build. Instead, each query gets a small tree of its own. The query and up to 15 closest references (one per species) are added to the precomputed backbone alignment with `mafft --add --keeplength`, which takes about a second. Columns with more than 50% gaps are trimmed, and FastTree builds the tree (GTR+Gamma). The tree is rooted on the reference farthest from the query. The sister group's common lineage is the placement, and the support of the query-plus-sister clade is reported. References much longer than a full gene, such as PR2 records that include introns or flanking genome, stay out of trees because they bloat the alignment.

## Tests

```
python -m pip install pytest
python -m pytest tests
```

Most tests need no external programs. The integration tests run BLAST, MAFFT and FastTree on synthetic bins built around real public sequences, plus a small calibration run on the bundled PR2 extract, and are skipped if those tools are missing. They take about two minutes. The work folders deliberately contain spaces. The real sequences are:

* *Ostreococcus tauri*: genomic 18S (PR2 `CR954212.101402.103167_G`), plastid-genome 16S (`CR954199.69730.71299_U`), and the RbcL protein (Swiss-Prot Q0P3J3), back-translated because Swiss-Prot has no nucleotide sequence.
* *Nannochloropsis oceanica*: genomic 18S (`AFGK01001789.14839.16627_U`) and plastid 16S (`KC598090.113385.114875_U`).

Swiss-Prot has no *Nannochloropsis* RbcL and NCBI was not reachable from the build machine, so there is no *Nannochloropsis* rbcL test yet. Adding one is a two-line change once `build-rbcl-ncbi` has been run on the PC.

The tests check the following:
* Each marker is found on the right contig and strand.
* A 420 bp intron inserted into the 18S is detected and removed.
* The rbcL extract translates back to the exact Swiss-Prot protein.
* A marker cut off at a contig end is reported as partial.
* Each marker gets the right genus or class.
* An empty bin gives nothing.
* With *Ostreococcus* left out of the references, its 18S is no longer a known species but still lands in Mamiellophyceae.
* Calibration hides the right taxa, including in the second search with `-negative_seqidlist`, recovers known cut-offs from synthetic data, and writes threshold files that the build commands read back.

`scripts/make_test_data.py` regenerates `tests/data/` from the PR2 release and Swiss-Prot.

### Checks against the full PR2 (not part of the test suite)

| Test bin | References | 18S result | Plastid 16S result |
|---|---|---|---|
| *O. tauri* | full PR2 | 100%, known species, genus *Ostreococcus*, tree sister *O. tauri* | 100%, *O. tauri* |
| *N. oceanica* | full PR2 | 100%, known species. The name stops at family level because *Nannochloropsis* and *Microchloropsis* 18S are identical | 100%, *N. oceanica* |
| *O. tauri* | PR2 without *Ostreococcus* | 95.7% to *Mantoniella*: **new order candidate**, tree sister *Bathycoccus* (same family, Bathycoccaceae), support 0.95. The right call is new genus. This is one of the roughly 4% of calls that come out two steps too novel. Under the old rule of thumb it was new genus | 95.6% to an unnamed Bathycoccaceae sequence: "known species", flagged `best_hit_unnamed`. The old rule of thumb said new family |
| *N. oceanica* | PR2 without *Nannochloropsis* and *Microchloropsis* | 99.6% to an unnamed environmental eustigmatophyte: "known species", flagged `best_hit_unnamed` | 90.1%: new genus candidate, which is right. The old rule of thumb said new order. Plastid 16S references for this class are sparse |

These were re-run with the calibrated cut-offs. The last two rows show why the flags matter. Against an environmental sequence, a match means the lineage is "seen but never named" rather than known. And a plastid-only novelty call can reflect a gap in the references rather than real novelty.

## Next steps

1. Run `build-rbcl-ncbi` on the PC, then `calibrate --marker rbcL`, and add a *Nannochloropsis* rbcL test. 18S and plastid 16S are already calibrated (`calibration/`).
2. Re-run `calibrate` when PR2 releases a new version. It takes under 2 hours on 4 cores.
3. Optionally add *tufA* and 28S as extra markers. The seed and reference machinery is generic.
