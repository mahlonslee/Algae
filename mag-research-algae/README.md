# mag-research-algae: the solver source the algae pilot builds from

A copy of the parts of the solver repository that the pilot uses, kept here so that a Linux
machine (a rented cloud machine, or CI) can build the same code the PC runs. It is a snapshot,
not the working repository: development and the package tests still happen in
`C:\LLM Projects\Algae_ID\mag-research` on the PC.

| | |
|---|---|
| Upstream | [ry-xu/mag-research](https://github.com/ry-xu/mag-research): code written by AI agents, steered by Ryan Xu. MIT licence ([LICENSE](LICENSE), [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)) |
| Copied from | the PC's clone, branch `algae/wp4-ceiling`, commit `7de32235c55b` ("tiers: package 4 test sets T5e, T9, T4d"), on 2026-12-13 |
| What that branch adds to upstream | the Windows port (`windows-port`), the algae profile and eukaryote changes of packages 1 to 3, and package 4's evidence-gated ceiling, which was still under test on the PC when this copy was made |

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
