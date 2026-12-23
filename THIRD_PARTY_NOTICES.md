# Third-party notices and attribution

This project builds on other people's work. Nothing here is affiliated with or endorsed by any of the authors below.

## Ryan Xu's mag-research (MIT)

The pipeline design, and the code in [`mag-research-algae/`](mag-research-algae/), come from [ry-xu/mag-research](https://github.com/ry-xu/mag-research), whose code and reports were written by AI agents steered by Ryan Xu. That folder keeps the upstream licence and copyright notice ([`mag-research-algae/LICENSE`](mag-research-algae/LICENSE), "Copyright (c) 2026 Better-MAGs Authors") and the upstream third-party notices, including NumPy (BSD-3-Clause) for the routines ported in `bm-onephase` ([`mag-research-algae/THIRD_PARTY_NOTICES.md`](mag-research-algae/THIRD_PARTY_NOTICES.md)). The patches and diffs in [`pc_runbook/patches/`](pc_runbook/patches/), [`research/package4/`](research/package4/) and [`research/review/`](research/review/) modify that same MIT code and contain excerpts of it, which stay under the upstream notice.

The packages `euk_qc`, `host_filter`, `genome_ani`, `marker_placement`, `pilot_runner`, `mag_submit`, `cloud` and `cross_os` were written for this project. Several follow steps that Xu's repository describes but does not publish (for example the eukaryote check and the 95% ANI / 25% AF novelty rule), and say so in their READMEs.

Upstream code that this project did **not** copy: Xu's GPL-3.0 parts (`tools/speedups/megahit_exact/`, `checkm2_cascade99/`, `gunc_cascade99/`) and the BSD-3-Clause-LBNL `metabat2_fast/`. If any of it is brought in later, it keeps its upstream licence in its own folder (see [`LICENSE`](LICENSE)).

## PR2 (MIT)

The 18S, plastid 16S, mitochondrial 16S and bacterial 16S seed sequences in `marker_placement/src/algae_markers/data/rrna_seeds.fasta`, the test files `marker_placement/tests/data/pr2_mini.fasta.gz` and `query_markers.fasta`, and the calibration tables in `marker_placement/calibration/` are taken from or measured on the [PR2 database](https://github.com/pr2database/pr2database) (seeds and test files: version 5.1.0; calibration tables: version 5.1.1).

```
MIT License

Copyright 2012-2021 D. Vaulot, L. Guillou, J. del Campo, F. Mahé and others

Permission is hereby granted, free of charge, to any person obtaining a copy of
this software and associated documentation files (the "Software"), to deal in
the Software without restriction, including without limitation the rights to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
of the Software, and to permit persons to whom the Software is furnished to do
so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

PR2 asks users to cite Guillou et al. (2013), *The Protist Ribosomal Reference database (PR2)*, Nucleic Acids Research 41:D597–D604.

## UniProt / Swiss-Prot (CC BY 4.0)

The RbcL protein seeds in `marker_placement/src/algae_markers/data/rbcl_seeds.faa` and `marker_placement/tests/data/rbcl_swissprot_lineage.fasta.gz` are UniProtKB/Swiss-Prot entries, used under the [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/) licence. Source: [UniProt](https://www.uniprot.org/), the UniProt Consortium. Records are cited by accession in the FASTA headers. Also `marker_placement/tests/data/rbcl_query.faa` (entry Q0P3J3). `marker_placement/tests/data/rbcl_swissprot_lineage.fasta.gz` is modified: the proteins were back-translated to DNA with one codon per amino acid and given lineages from PR2.

## EMBL-EBI genome_uploader (Apache-2.0)

`mag_submit/src/mag_submit/data/metagenomes.txt` is the list of metagenome taxa ENA accepts, taken from [genome_uploader](https://github.com/EBI-Metagenomics/genome_uploader) 3.1.1 (`constants.METAGENOMES`), Copyright 2017-2025 EMBL-EBI, licensed under the [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0).

## Public sequencing data (INSDC)

The pilot works on public reads from NCBI SRA / ENA / DDBJ. Following Xu's own practice, every genome this project produces should keep its source Run, BioSample and BioProject accessions, and any work that uses a specific genome should cite the originating BioProject(s), crediting the teams that collected and sequenced the samples.

## Tools used but not redistributed

The pipeline calls external programs, libraries, services and databases that are installed or reached separately and are not included here, each under its own terms. They include, among others: DIAMOND, BLAST+, MAFFT, FastTree, Tiara, compleasm and BUSCO lineage sets, EukCC, sra-tools, barrnap, skani (for comparison runs), IQ-TREE (optional), HMMER via pyhmmer, the Pfam and TIGRFAM marker HMMs, numpy, scipy, pandas and numba, the AWS CLI, NCBI E-utilities and Datasets, GenBank rbcL records, NCBI Taxonomy, and the host reference genomes listed in `host_filter/hosts/`.
