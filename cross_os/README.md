# Windows against Linux: do both builds give the same answer?

The pilot assembles in the cloud on Linux and finishes on the PC under Windows. Before a cloud
assembly stands in for a PC one, the two builds should be shown to agree. This folder holds the
checks, from cheapest to most complete.

## 1. Simulated reads, in CI on every change (automatic)

`.github/workflows/cross-os.yml` builds `bm-graph`, the solver library and the marker scanner
from [`mag-research-algae/`](../mag-research-algae/README.md) on a Linux and a Windows runner,
runs the Rust and Python unit tests that need no external data on both, assembles the same
simulated reads on both (three genomes at 40x, 15x and 6x that share a repeat, with base
qualities that vary as on a real run and about 1% errors), and fails unless every output file is
the same bytes on both systems, and at 2 and 4 threads.

```
python cross_os/simulate.py sim                       # the reads: same bytes on every system
bm-graph --out sim/graph --threads 4 --pairs sim/r_1.fastq,sim/r_2.fastq --max-bases 10000000000 --max-ram-gb 8
python cross_os/fingerprint.py make sim/graph linux.json --ref sim/ref.fa
python cross_os/fingerprint.py compare linux.json windows.json
```

Result on 2026-12-13: the Windows and Linux builds give the same bytes in all twelve output
files (76 contigs, 534,895 bp of the 550,000 bp simulated, N50 117,084), at 2 and at 4 threads.

## 2. A real sample the PC has already assembled (first try: close, not yet like for like)

T1 (*O. tauri* culture, SRR38913340, 8,333,334 reads, 1.26 Gbp) was assembled on Linux from the
SRA copy on AWS and compared with the graph the PC made under Windows
(`C:\LLM Projects\Algae_ID\work\tiers\T1\asm`):

| | PC, Windows, 24 threads | Linux, 4 threads |
|---|---|---|
| Reads and bases loaded | 8,333,334 / 1,258,333,434 | the same |
| Solid 19-mers | 19,088,946 | the same |
| Bases changed by error correction | 2,177,907 | 2,206,710 |
| Contigs | 3,268 | 3,320 |
| Assembly | 15,807,132 bp | 15,763,063 bp |
| N50 | 126,456 | 124,539 |
| Wall time | 210 s | 277 s |

The two assemblies agree to within 0.3% in size and 1.5% in N50 but are not the same bytes. The
thread count is not the reason: on Linux, a 1.2 M read subset of the same sample gives identical
files at 2 and at 4 threads. The first difference is in error correction, which reads the base
qualities, while the bases themselves agree (same solid k-mer count). That points at the input:
the PC's reads for the test tiers came from ENA's FASTQ files and these came from an SRA dump,
which can carry different quality values for the same bases. This is not confirmed, because the
PC's read files are on D: and the PC was left alone while its tests run.

To settle it, compare like for like: `sha256sum` of the PC's two T1 FASTQ files against the
Linux ones, or assemble on Linux from a copy of the PC's files. Section 3 does the same at full
size with reads that both systems fetch the same way. The graphs of T2 and T4 can be compared
the same way afterwards:

```
python cross_os/fingerprint.py make <graph folder> pc_T1.json --label pc
python cross_os/fingerprint.py compare pc_T1.json linux_T1.json
```

If graphs made from identical reads are identical, the solver sees the same input on both
systems and assembly needs nothing more. If they differ, the difference is measured where it
matters: the same solver on both graphs, bins compared by size, tier and ANI between the two.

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
