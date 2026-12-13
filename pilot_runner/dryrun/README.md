# Dry run of the pilot runner

An end-to-end run of `pilot_runner` through its command line, with real tools where they
can be had and small stand-in data, to catch problems before the first real job on the PC.

| Part | Real or stand-in |
|---|---|
| Runner, config file, command line | Real. The config is written the way `pilot.example.toml` is, with single-quoted paths and a space in every data folder |
| `prefetch`, `fasterq-dump`, `fastq-dump` | Real, downloading real runs from NCBI: SRR1553607 (203,445 spots, 2 x 101 bp, prefetched), SRR1553608 (streamed with `-X`), SRR1553609 (co-assembly). With `--mirror`, `prefetch` and the accession lookup are replaced by local copies of those runs, for machines that cannot reach NCBI; `fasterq-dump` and `fastq-dump` still run for real |
| DIAMOND, `euk_qc` | Real, on a 105-protein database with a 22-node NCBI-format taxonomy |
| `algae_markers` with BLAST+, MAFFT, FastTree | Real, with references built from the PR2 test subset |
| Assembler (`bm-graph`) | Stand-in (`stubs/bm_graph.py`): reads the FASTQ as an assembler would and checks it is valid and paired, then writes a token graph |
| Solver (`opus_onephase.run`) | Stand-in (`stubs/opus_onephase`): hands out an algal bin with real *Ostreococcus* 18S, a bacterial bin, a 3 kb fragment and a plastid circle with real *Ostreococcus* plastid 16S |

Scenarios, on one data folder: `check` and `plan`; a hard kill during assembly (like a power
cut), then resume; Ctrl+C during binning, then resume; the whole list including a
co-assembly and a skipped single-end run; an assembler failure, then `--retry-failed`; the
`STOP` file; and `reset --from qc` on a finished job. Then the results are checked: download
modes and spot caps, tiers, placements, archive contents and clean-up.

```
python pilot_runner/dryrun/dryrun.py "C:\LLM Projects\Algae_ID dryrun" --bio-bin C:\bio\bin
```

`--bio-bin` is the folder holding the sra-tools, DIAMOND, BLAST+ and FastTree programs (MAFFT
can be on PATH instead). It takes about five minutes. The GitHub Actions workflow
`pilot-dryrun.yml` runs it on Windows with the official Windows builds of every tool.
