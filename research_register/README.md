# research_register

Per-bin "Research History": an append-only evidence log and the current verdict for each algal bin.

The live register is `D:\Algae_Data\register` (override with `--root` or `RESEARCH_REGISTER`):

| File | What it holds |
|---|---|
| `evidence.tsv` | One row per piece of evidence. Never edited or deleted; a correction is a new row. |
| `verdicts.tsv` | The current verdict per (job, bin): the latest row that set one. Rebuilt after every add. |
| `raw/<source>/` | Frozen raw results (e.g. MGDB hits) named by date, bin and a sha256 prefix. |

The verdicts are `known_species`, `known_species_no_genome`, `previously_observed_unnamed`, `candidate_new_species`, `candidate_new_genus_or_deeper`, `contamination_or_host`, `artefact`, `not_algal` and `unresolved`. A verdict always needs a reason. A later verdict replaces the current one only if its source has equal or higher precedence (manual > literature > batch_review > organelle_ani, genome_ani, 18S, plastid_marker > mgdb, biosample > pipeline); at equal precedence the latest wins. Lower-precedence rows stay in the evidence log. Writers take a `register.lock` file (create-exclusive, 30 s timeout) around append and rebuild; entry ids are one above the highest existing id.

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

Each row can carry its alignment context: `seq_type` (aa or nt; required when a marker or MGDB row has an identity value), `aln_len`, `qcov`, `scov` and `independence_key`. The `independence_key` is stored so that rows from one plastid or one source sample can be recognised as a single observation; nothing in this package de-duplicates on it yet, so a reviewer or later script must group by it. Older registers are migrated automatically: the old file is copied to a timestamped `evidence.tsv.bak-*` and the new file is swapped in atomically, so a crash leaves the original in place.

Rules:
- Before any MGDB search, run `seen` on the protein id, because the hourly quota is small.
- Freeze every MGDB result with `--raw-json`.
- An MGDB "no hit" is evidence, but it is not novelty.
- Seeding is idempotent per run label. A new pilot run adds new pipeline rows. For a bin whose verdict was already set by review (any non-pipeline source), the new row is recorded as evidence only, so the reviewed verdict stays.

Standard library only. Tests: `PYTHONPATH=src python -m pytest -q`.
