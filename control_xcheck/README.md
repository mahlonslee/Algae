# control_xcheck: an independent Linux check of the positive controls

The pilot's own verdict on the controls (`pilot_runner controls`) rests on euk_qc, which grades
completeness with the ported `bm-scg-m4` scanner and finds contamination with DIAMOND votes. Both
were written for this project. This package checks the same control bins with the standard
eukaryote tools that run only on Linux, and against the published genome of each control alga,
so that a pass or fail does not depend on our own code alone.

| Tool | Version | What it answers here |
|---|---|---|
| [compleasm](https://github.com/huangnengCSU/compleasm) | 0.2.10 | Completeness and duplication with the same BUSCO odb12.2 sets euk_qc uses on the PC (stramenopiles for *Phaeodactylum* and *Nannochloropsis*, chlorophyta for *Chlamydomonas*), plus eukaryota |
| [EukCC 2](https://github.com/EBI-Metagenomics/EukCC) | 2.3.1 | Completeness and contamination with its own lineage-specific marker sets, a second opinion on euk_qc's effective duplication |
| [Tiara](https://github.com/ibe-uw/tiara) | 1.0.3 | Share of the bin that looks eukaryotic, organellar or prokaryotic, against what euk_qc removed as prokaryote |
| [skani](https://github.com/bluenote-1577/skani) | 0.4.0 | Whether the bin is the expected species (ANI ≥ 95% over ≥ 25% of the bin) and how much of the published genome it covers |
| NCBI `datasets` | 18 | Downloads the published genomes |

Not used:

- **GUNC** detects chimeras from prokaryote gene families and has no eukaryote reference, so it
  says nothing useful about an algal bin. euk_qc's own chimera check stands alone.
- **FCS-GX** (NCBI's contamination screen) is the strongest independent contamination check,
  but its database needs about 470 GB of disk and is meant to sit in RAM. That needs a large
  rented machine, which costs money; it can be added later as an optional step.

## What it reports

For each control it profiles the published genome(s) and every bin, picks the bin that is the
control's alga (same species by skani, most of the reference covered), and writes:

- `xcheck_report.md`: the tables below and a verdict.
- `xcheck_refs.tsv`: each reference's assembly, size, GC and every tool's score. This is the
  ceiling: a finished genome does not reach 100% with any marker set, so a bin is best read
  against what its own reference gets.
- `xcheck_bins.tsv`: each bin's scores beside euk_qc's.
- `xcheck_checks.tsv`: the checks on each bin.

| Check | Compared | AGREE / NEAR / DISAGREE |
|---|---|---|
| Species | skani ANI and aligned fraction to the published genome | same species or not |
| Completeness | euk_qc vs compleasm, same lineage set | within 10 / 20 points |
| Duplication | euk_qc raw duplication vs compleasm D | within 5 / 10 points |
| Contamination | euk_qc effective duplication vs EukCC contamination | within 5 / 10 points |
| Completeness (EukCC) | euk_qc vs EukCC | within 10 / 20 points (EukCC uses other markers, so read with care) |
| Prokaryote share | % of bin bp euk_qc removed as prokaryote vs % Tiara calls prokaryote | within 5 / 10 points |
| Tier | euk_qc's tier vs the same HQ/MQ lines on compleasm completeness and EukCC contamination | same or not (the HQ rRNA rule is not applied) |
| Reference recovered, completeness vs reference, nuclear size | | INFO only |

The independent tools run on the bin as the solver wrote it; euk_qc's numbers are after its
cleaning. A small gap in that direction (euk_qc higher purity) is expected. The run exits 1 when a
check on a target bin is DISAGREE, 0 otherwise. Thresholds are in `src/control_xcheck/controls.py`.

## Where it runs

**GitHub Actions, free.** The repository is public, so its Linux runners cost nothing. The
workflow `.github/workflows/control-xcheck.yml` runs one runner per control, in parallel:

- On every pull request that changes this folder: the unit tests, then the **self-test**: every
  published genome is downloaded and scored, and the *Phaeodactylum* genome is also checked as a
  bin with 5% *E. coli* mixed in (Tiara should see about 5% prokaryote, EukCC little
  contamination, since bacterial genes are not eukaryote markers).
- On real bins, started either way:
  - **Actions tab** > *control cross-check* > *Run workflow*, with the URL of the archive below.
  - **A request file**: commit `control_xcheck/requests/<name>.json` holding
    `{"bins_url": "https://...", "jobs": ["SRR37784535"]}` to any branch; the push starts it.

The report is on the run's summary page; the tables are also in the log and the result files in
the `xcheck-<control>` artifact. A runner has 4 cores, 16 GB of memory and a 6 hour limit; EukCC
on the 111 Mb *Chlamydomonas* genome is the slowest step.

**Any Linux machine** with internet access (a cloud VM, WSL on the PC):

```sh
bash control_xcheck/setup_linux.sh          # about 10 min, no root; tools in ~/xc, EukCC database several GB
source ~/xc/xc.env
PYTHONPATH=control_xcheck/src python -m control_xcheck run --out xc_out --spike 5        # self-test
PYTHONPATH=control_xcheck/src python -m control_xcheck run --out xc_out --bins batch0_bins.tar.gz
```

It needs `github.com`, `conda.anaconda.org`, `ftp.ebi.ac.uk` (EukCC database),
`busco-data.ezlab.org` (BUSCO sets) and NCBI (`api.ncbi.nlm.nih.gov`, `ftp.ncbi.nlm.nih.gov`).
Steps are skipped when their output exists, so a run can be repeated after an interruption.

## Getting the bins off the PC

After the controls finish, on the PC (standard-library Python, nothing to install):

```powershell
$env:PYTHONPATH = 'C:\LLM Projects\Algae_ID\Algae\control_xcheck\src'
python -m control_xcheck pack --results D:\Algae_Data\pilot\results --out D:\Algae_Data\batch0_bins.tar.gz
```

It takes each control's `bins\kept_bins\` and `qc\euk_qc\summary.tsv` (the scratch layout
`bin\kept_bins\` works too), leaves out bins euk_qc rejected and bins under 5 Mb
(`--min-mb`, `--include-rejected`), and writes one archive, about 50 to 80 MB for the three
controls. Upload it anywhere that gives a direct https link, for example a GitHub release on
this repository (`gh release create controls-batch0 D:\Algae_Data\batch0_bins.tar.gz --prerelease`;
note that a release on a public repository is public) or a file-sharing link that downloads
the file itself, and pass that URL.

## Tests

```sh
pip install -e "control_xcheck[test]" && cd control_xcheck && python -m pytest -q
```

The tests run the whole pipeline offline with stand-ins that write each real tool's output
format (checked against the versions above).
