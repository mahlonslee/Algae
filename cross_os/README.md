# Windows against Linux: do both builds give the same answer?

The pilot assembles in the cloud on Linux and finishes on the PC under Windows. Before a cloud
assembly stands in for a PC one, the two builds should be shown to agree. This folder holds the
checks, from cheapest to most complete.

## 1. Simulated reads, in CI on every change (automatic)

`.github/workflows/cross-os.yml` builds `bm-graph`, the solver library and the marker scanner
from [`mag-research-algae/`](../mag-research-algae/README.md) on a Linux and a Windows runner,
runs the Rust and Python unit tests that need no external data on both, assembles the same
simulated reads on both (three genomes at 40x, 15x and 6x that share a repeat, 1% errors), and
fails unless every output file is the same bytes on both systems, and at 2 and 4 threads.

```
python cross_os/simulate.py sim                       # the reads: same bytes on every system
bm-graph --out sim/graph --threads 4 --pairs sim/r_1.fastq,sim/r_2.fastq --max-bases 10000000000 --max-ram-gb 8
python cross_os/fingerprint.py make sim/graph linux.json --ref sim/ref.fa
python cross_os/fingerprint.py compare linux.json windows.json
```

On Linux the assembly is 42 contigs, 539,929 bp of the 550,000 bp simulated, N50 117,104, and
identical at 2 and 4 threads (2026-12-13).

## 2. Real samples the PC has already assembled (next)

The PC's test tiers were assembled under Windows during the solver work, and their graphs are
kept in `C:\LLM Projects\Algae_ID\work\tiers\T*`. Assemble the same reads on Linux and compare:

| Tier | Sample | Input | Compare |
|---|---|---|---|
| T1 | *O. tauri* culture | 1.26 Gbp | graph fingerprint |
| T2 | Hawaii pond metagenome | 1.42 Gbp | graph fingerprint |
| T4 | *Chlamydomonas* plus 3 bacteria | 3.22 Gbp | graph fingerprint, then the solver's bins |

`fingerprint.py make` on each folder, on each system, then `compare`. If the graphs are
identical, the solver sees the same input on both systems and nothing more is needed for
assembly. If they differ, `compare` shows which files and by how much, and the difference is
measured where it matters: the same solver run on both graphs, bins compared by size, tier and
ANI between the two.

## 3. The three positive controls, in the cloud (the $5 test session)

One control (for example SRR37784535, *Phaeodactylum*) assembled in the cloud at the full
10 Gbp and on the PC as part of batch 4a. This gives three things at once: the cross-system
comparison at the pilot's real size, the cloud machine's measured speed against the PC's, and a
first exercise of `run --until assemble`, the transfer and `import-graphs`.

## 4. A second opinion from tools that only run on Linux

Our completeness, contamination and host-screening calls (`euk_qc`, `host_filter`) have so far
been tested only against themselves. The field's standard tools are Linux-first and can run on
the same bins in the cloud or in CI:

| Tool | Checks | Compared with |
|---|---|---|
| BUSCO / compleasm | completeness and duplication on the same odb12 lineages | `euk_qc scan-markers` |
| Tiara, EukRep | eukaryote, organelle or prokaryote, per contig | euk_qc's taxon votes and organelle typing |
| MetaEuk + taxonomy | protein-based taxon per contig | the DIAMOND votes |
| skani | ANI against published genomes | `genome_ani` (a k-mer estimate) |

Agreement on the positive controls, where the answer is known, is the test. This is step two:
it needs the whole pipeline and its databases on Linux, which the assembly-only cloud setup
does not.
