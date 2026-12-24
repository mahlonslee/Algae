# mag-research-algae: the solver source the algae pilot builds from

A copy of the parts of the solver repository that the pilot uses, kept here so that a Linux
machine (a rented cloud machine, or CI) can build the same code the PC runs. It is a snapshot,
not the working repository: development and the package tests still happen in
`C:\LLM Projects\Algae_ID\mag-research` on the PC.

| | |
|---|---|
| Upstream | [ry-xu/mag-research](https://github.com/ry-xu/mag-research): code written by AI agents, steered by Ryan Xu. MIT licence ([LICENSE](LICENSE), [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)) |
| Copied from | the PC's clone, branch `windows-port`. The Rust crates and most of the driver: commit `7de32235c55b`, 2026-12-13. The driver was brought up to commit `5b52408` (2026-12-16) and then `2c07154` (2026-12-17) |
| What that branch adds to upstream | the Windows port, the algae profile and eukaryote changes of packages 1 to 3, package 4's evidence-gated ceiling (200 Mb under `--algae`), the soup rescue, the depth split and the wider rejoin rule. Later fixes to the assembler, the marker scanner and the graph loader were made in this repository |

Driver changes since the 13 December copy, all in `python/opus_onephase`:

| Change | Files | Switch |
|---|---|---|
| **Depth split** (16 December): a bin that holds two depth populations, at least 2.5-fold apart, with 10 Mb or more in the high part and 5 Mb or more in the low part, is split before the contigs are written, so the deeper genome is not written twice | `depth_split.py`, `run.py` | `depth_split_min_hi_bp=0` |
| **Soup rescue**: a bin parked as a mixture is kept and flagged when it carries 25 or more eukaryote markers | `replicon_filter.py`, `run.py` | `euk_rescue_min=0` |
| **Bin ceiling** under `--algae`: 200 Mb (was 150 Mb) for a bin the markers confirm as one eukaryote, with up to 25% marker duplication (was 10%) | `run.py`, `engine.py` | `--set max_genome_bp_euk_pos=150e6`, `--set euk_ceiling_max_dup=0.10` |
| **Rejoin rule** (15 December): links are compared with bins that are not themselves pieces of the same host, and up to 3 shared bacterial-type markers are allowed at 1 per Mb or less | `euk_join.py` | |
| **Wider rejoin rule** (17 December): a piece of 1 Mb or more with 20 or more eukaryote markers, at the host's depth, may carry up to 4 bacterial-type hits per Mb | `euk_join.py` | `prok_strong_per_mb=0` in `EukJoinParams` |

The wider rejoin rule was written on one sample (ERR868420) and has made one join, so it is not
independently tested. The depth split also removes some real sequence of the genome it keeps.

## What is here

| Path | What | Used by the pilot for |
|---|---|---|
| `crates/bm-graph` | Multi-k assembler with in-graph read mapping (Rust, no crates.io dependencies) | assembly, on the PC or in the cloud |
| `crates/bm-onephase` | Solver core, a shared library (`bm_onephase.dll` / `libbm_onephase.so`) | binning |
| `crates/bm-scg-m4` | Single-copy marker HMM scanner (`bm-scg`) | binning, and euk_qc's completeness scan |
| `python/opus_onephase` | The solver driver and its tests | binning |

Not copied: `bm-uemb`, `bm-sketch`, `bm-qc`, `tools/speedups/` (the GPL-derived parts live
there), `bench/`, `docs/`, `data/` and `results/`. The pilot does not use them.

## Build

Linux (Ubuntu 24.04: `sudo apt-get install build-essential libdeflate-dev zlib1g-dev`, plus Rust):

```sh
for c in bm-graph bm-onephase bm-scg-m4; do
  cargo build --release --manifest-path mag-research-algae/crates/$c/Cargo.toml
done
```

Windows: as on the PC, with `LIBDEFLATE_LIB_DIR` and `ZLIB_LIB_DIR` naming vcpkg's
`installed\x64-windows-static-md\lib` (see `pc_runbook/run_pc.ps1`, `Build-Crates`).

Checked on Linux on 2026-12-13 (Rust 1.97, x86-64): all three crates build; `cargo test` for
`bm-onephase` passes (5 tests); `test_overlaps` (11), `test_bucket_solver` (6), `test_euk_join`
and `test_gc_exposure` (8) pass. `test_engine`, `test_rust_parity` and `test_modules` need
graphs and marker HMM files that are only on the PC, so they were not run here.
[`cross_os/`](../cross_os/README.md) compares Linux and Windows builds on the same reads: in CI both give byte-identical assemblies.

## Updating this copy

When the solver changes on the PC (for example when package 4 is merged), copy the same folders
again and update the commit in the table above. Do not edit files here: a change made only in
this copy would make the cloud build differ from the PC's.
