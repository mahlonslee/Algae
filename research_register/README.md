# research_register

Per-bin "Research History": an append-only evidence log and the current verdict for each algal bin.

The live register is `D:\Algae_Data\register` (override with `--root` or `RESEARCH_REGISTER`):

| File | What it holds |
|---|---|
| `evidence.tsv` | One row per piece of evidence. Never edited or deleted; a correction is a new row. |
| `verdicts.tsv` | The current verdict per (job, bin): the latest row that set one. Rebuilt after every add. |
| `raw/<source>/` | Frozen raw results (e.g. MGDB hits) named by date, bin and a sha256 prefix. |

The verdicts are `known_species`, `known_species_no_genome`, `previously_observed_unnamed`, `candidate_new_species`, `candidate_new_genus_or_deeper`, `contamination_or_host`, `artefact`, `not_algal` and `unresolved`. A verdict always needs a reason.

The sources are `pipeline`, `genome_ani`, `18S`, `plastid_marker`, `organelle_ani`, `mgdb`, `biosample`, `literature`, `batch_review` (LLM review jobs) and `manual`.

```
python -m research_register seed --bins D:\Algae_Data\pilot\report\pilot_bins.tsv --run pilot-2026-12-17
python -m research_register seen "<hash>#<len>"          # exit 0 = already searched
python -m research_register add --job SRR.. --bin ns1bin0074 --source mgdb --method seq_search \
    --query-id "<hash>#<len>" --target "<best hit>" --value 99.1 --raw-json hits.json \
    --verdict unresolved --reason "..." --by Claude
python -m research_register show --job SRR.. --bin ns1bin0074
python -m research_register verdicts --verdict candidate_new_species
```

Each row can carry its alignment context: `seq_type` (aa or nt; required when a marker or MGDB row has an identity value), `aln_len`, `qcov`, `scov` and `independence_key`. Rows that share an `independence_key`, such as several genes from one plastid or hits from one source sample, count as one observation. Older registers are migrated automatically, and the previous file is kept as `evidence.tsv.bak-*`.

Rules:
- Before any MGDB search, run `seen` on the protein id, because the hourly quota is small.
- Freeze every MGDB result with `--raw-json`.
- An MGDB "no hit" is evidence, but it is not novelty.
- Seeding is idempotent per run label. A new pilot run adds new pipeline rows. For a bin whose verdict was already set by review (any non-pipeline source), the new row is recorded as evidence only, so the reviewed verdict stays.

Standard library only. Tests: `PYTHONPATH=src python -m pytest -q`.
