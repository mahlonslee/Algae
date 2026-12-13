# Algae: finding new algal genomes in public metagenomes

> [!WARNING]
> **Experimental and in development. Not for research conclusions or production use.**
>
> - Nothing here is validated or peer reviewed. The pilot has not finished, and its results, thresholds and genome calls may be wrong.
> - The code, data and results should not be relied on for scientific claims, database submissions or other decisions until they are validated.
> - There is no support, and no warranty (see [LICENSE](LICENSE)). Interfaces and outputs change without notice.
> - Outside readers are welcome to look at, run and evaluate the code.
>
> **Before you publish anything based on this project** (a paper, preprint, dataset, genome deposit or public claim), please contact the owner first by [opening a GitHub issue](https://github.com/mahlonslee/Algae/issues). These are requests, not licence conditions: the code is MIT-licensed. It helps avoid reporting results that are already known to be wrong.

## What this is

An independent, AI-assisted learning project that extends Ryan Xu's genome-discovery pipeline ([ry-xu/mag-research](https://github.com/ry-xu/mag-research)) from prokaryotes (bacteria and archaea) to eukaryotic microalgae. Xu's agents rewrote metagenome assembly and binning to run fast on ordinary CPUs and mined about 62,000 public metagenomes. This project adapts that approach to algae: eukaryote-aware binning, host-DNA removal for samples from corals, sponges, lichens and aquatic plants, eukaryotic quality checks, and placement on the tree with 18S, plastid 16S and rbcL. Most of the code and the reports were written by AI agents (Claude), directed by the owner.

It is not affiliated with or endorsed by Ryan Xu or any upstream tool's authors.

## Layout

| Path | What |
|---|---|
| [`mag-research-algae/`](mag-research-algae/) | Snapshot of the parts of Xu's solver the pilot uses (assembler `bm-graph`, solver core and driver, marker scanner), with the Windows port and the algae changes. Keeps Xu's MIT licence |
| [`euk_qc/`](euk_qc/) | Eukaryote quality and contamination check for algal bins, including organelle separation |
| [`host_filter/`](host_filter/) | Removes host DNA from bins using the host's reference genome |
| [`marker_placement/`](marker_placement/) | Extracts 18S, plastid 16S and rbcL, names them, makes a novelty call and places them on a tree |
| [`genome_ani/`](genome_ani/) | Genome-level novelty check (95% ANI over 25% of the bin) against published algal genomes |
| [`pilot_runner/`](pilot_runner/) | One resumable command that runs the pilot jobs end to end, with a results dashboard |
| [`mag_submit/`](mag_submit/) | Prepares genomes for NCBI / ENA deposit. It never submits anything |
| [`cloud/`](cloud/) | Assembling on a rented Linux machine, finishing on the PC |
| [`api_jobs/`](api_jobs/) | Text jobs (code review, run sorting, sample metadata) prepared for the Claude API batch lane, run from the PC on included API credit |
| [`control_xcheck/`](control_xcheck/) | Independent Linux check of the positive controls with compleasm, EukCC, Tiara and skani against the published genomes, on free GitHub runners |
| [`cross_os/`](cross_os/) | Checks that Windows and Linux builds give the same answer |
| [`pc_runbook/`](pc_runbook/) | The Windows PC runbook and patches |
| [`research/`](research/) | Plans, reviews, shortlists, cost and scale estimates. Start with [`ryan-xu-pipeline-dossier.md`](research/ryan-xu-pipeline-dossier.md) and [`algae-adaptation-plan.md`](research/algae-adaptation-plan.md) |
| [`.github/workflows/`](.github/workflows/) | CI: package tests on Linux and Windows, the cross-OS build check and the pilot dry run |

Each package folder's README explains how to install, run and test it.

## Working on this repo

`main` is the base branch. Open every pull request against `main`; the old `claude/project-thread-7tac4o` branch is kept only for history. A pull request merges once the `ci-gate` check passes, which waits for every Windows and Linux test job the change started. Known-good milestones can be tagged, and a bad change is undone with a revert, never a force-push.

## Licence and credit

The project is under the [MIT licence](LICENSE), the same as Xu's original code. [`mag-research-algae/`](mag-research-algae/) keeps Xu's own MIT notice. No GPL-3.0 code is included. If any is added later (for example from Xu's GPL-3.0 tool patches), it will sit in its own folder under GPL-3.0. Upstream credits and the licences of bundled reference data (PR2, UniProt/Swiss-Prot) are in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). The people whose work, data and methods the project relies on are credited, with references, in [CREDITS.md](CREDITS.md), as completely as we know how.

If you use this work, please credit Ryan Xu's [mag-research](https://github.com/ry-xu/mag-research) as the origin of the pipeline, cite the BioProject(s) of any public sequencing data a genome came from, and cite the tools and databases in [CREDITS.md](CREDITS.md) that your result depends on.
