# API batch jobs: Thursday's three pilots

Everything needed to run the first three jobs of the [offload plan](https://claude.ai/artifact/Bb85BcJkgYuHACcDeiXb6K) on the included Claude API credit, from the Windows PC. Nothing here has run against the real API yet. It was tested offline against stand-in servers.

The three pilots together should cost **about $0.16, at most about $0.21**, almost all of it the code review, from the included credit only.

| Pilot | Plan workflow | Items | Model | Lane | Expected | Worst case |
|---|---|---|---|---|---|---|
| Code review | 6 | 3: package 3 Revision 6, PR 27, PR 28 | Sonnet, effort medium | Batch, 50% off | $0.25 | $0.37 |
| Tier-5 run sorting | 3 | 5 tier-5 runs | Haiku | Batch, 50% off | under $0.01 | under $0.01 |
| Habitat metadata | 2 | 4 pilot runs: acid hot spring, marine, snow and ice, lichen | Haiku | Batch, 50% off | under $0.01 | under $0.01 |

The pilot items go to the Message Batches API as three small batches, submitted together and then collected. Small batches usually finish within minutes, and the limit is 24 hours. `-Lane realtime` sends them through the real-time API at full price instead (about $0.32) when the answers are needed at once. A full run after a pilot is also a batch, and only after Dan's go-ahead.

### Checked against the official batch rules (2026-12-16)

Against [batch processing](https://platform.claude.com/docs/en/build-with-claude/batch-processing), [prompt caching](https://platform.claude.com/docs/en/build-with-claude/prompt-caching) and [pricing](https://platform.claude.com/docs/en/about-claude/pricing):

- **Discount:** 50% off input and output for Message Batches requests only. Nothing here uses `claude -p`, the Agent SDK or Managed Agents.
- **Unsupported features:** none used. No `stream`, `speed` (fast mode), `fallbacks` or async tools, and every `max_tokens` is 500 to 16,000.
- **Limits:** the largest job, all 738 tier-5 runs, is about 6 MB, far under 100,000 requests and 256 MB. Each `custom_id` is at most 59 characters of letters, digits, `_` and `-`, and is unique. Results are matched by `custom_id`, not by order.
- **Caching:** `build` adds `cache_control` `{"type": "ephemeral", "ttl": "1h"}` to the shared system prompt when a job has 2 or more items and the prompt reaches the 512-token minimum for a cached prefix. All three jobs qualify, at about 1,000 to 2,300 tokens of instructions. The 1-hour TTL is the one the docs recommend for batches. Hits are best effort (30% to 98%). On 3 to 5 items caching saves nothing, but the pilots keep it so they match the full runs.
- **Expiry and retention:** unfinished requests expire after 24 hours and are not billed. `wait` stops after 25 hours, and results are collected straight away, well inside the 29 days they are kept.
- **Thinking counts against `max_tokens`.** Sonnet 5.5 and Haiku 5.5 think by default (adaptive thinking; Sonnet's default effort is high, Haiku's medium), and the thinking tokens are billed as output and come out of `max_tokens`. The first code-review pilot (2026-12-17, `max_tokens` 6,000) spent every token thinking and returned no review text, for $0.22. The code review now uses `max_tokens` 16,000 at effort medium, set by `set_request_params.py` after `build`, which does not write these settings. `--thinking off` turns thinking off (Sonnet 5.5 takes `between_tools`, Haiku `disabled`). The same first run cut short one of five tier-5 answers (500 tokens) and all four habitat answers (1,500), so both Haiku jobs now run with thinking off, at 1,000 and 3,000 tokens: they extract and label from text in the request, which needs little reasoning.
- **Prices:** the skill's price table (verified 2026-12-13) matches the pricing page. Batch rates: Haiku 5.5 $0.05 / $0.25, Sonnet 5.5 $1 / $5, Opus 5.5 $2 / $10 per million input / output tokens. Haiku prompts over 100,000 tokens cost 5 times as much, and no item here comes near that. Web search, used later by workflow 4, is $10 per 1,000 searches and is not discounted; the plan's estimate already counts it at full price.

## Rules these scripts follow

- **Included credit only.** The skill's scripts refuse to run until `--attest` confirms, once per billing cycle, that the Console organization has auto-reload off and no purchased balance. A local ledger stops any job whose worst case would pass the $90 cap. When the credit runs out, the job waits for the next cycle. Nothing is bought.
- **Never on the Max plan.** These are plain API calls with the Console key. No `claude -p`, nothing started from the Claude app.
- **The key is never printed or read by Claude.** Dan types it once at a hidden prompt (`--save-key`). It must not go in `ANTHROPIC_API_KEY`: if it is there, interactive Claude Code bills the API instead of the plan.

## What is in this folder

| Path | What |
|---|---|
| `run_pilots.ps1` | Runs preflight, then gathers, builds and sends only the pilot items of each job, as batches by default. Never sends a full run |
| `ncbi_text.py` | Gather step for tiers 5 and habitat. Writes one text file per run from NCBI: the project's table row, the source BioSample (all attributes) and the BioProject title and description. Standard library only |
| `code_review/instructions.md` | System prompt for the reviewer |
| `code_review/inputs/` | The three review inputs. `wp3-rev6.md` is the three trimmed diffs plus the results table, the same material the app's review of 2026-12-12 saw. `pr27-dashboard.md` and `pr28-mag-submit.md` are the PR descriptions and squash-merge diffs (ENA's metagenome list is left out of PR 28 as data) |
| `code_review/gather_review.py` | Builds a review input from diff files or a git commit, for later PRs |
| `tier5_triage/instructions.md` | System prompt: label each run `likely_alga`, `other_protist`, `host_or_single_organism` or `unclear`, with quoted evidence, as JSON |
| `tier5_triage/tier5_runs.csv` | The 738 tier-5 runs from the scale forecast, with STAT's numbers |
| `tier5_triage/pilot_runs.txt`, `spare_runs.txt` | The 5 pilot runs and 3 spares |
| `habitat_metadata/instructions.md` | System prompt: MIMAG location and ENVO environment fields with their source quoted, conflicts flagged, nothing invented, as JSON |
| `habitat_metadata/pilot_runs.txt` | The 4 pilot runs |
| `tests/` | Offline tests (`py -m pytest api_jobs/tests`) |
| `work/` | Created on the PC: gathered inputs and copies of the pilot answers. Not committed |

The batch request JSONL is written on the PC by the skill's `batch_run.py build`, from these instructions and inputs. That's in `%USERPROFILE%\.api-credit-offload\jobs\<job>\requests.jsonl`. It is built there rather than committed because the tier-5 and habitat inputs come from NCBI on the PC, and `build` is where the budget estimate and prompt caching are set up.

## Thursday, step by step

The PC already has a copy of this folder and the skill's scripts in `C:\LLM Projects\Algae_ID\api-jobs`. That keeps the pilot runner's clone in `...\Algae` untouched while pilot batches run there. Use a plain PowerShell window for everything below.

**1. Claim the credit (browser, about 2 minutes).**
On claude.ai, go to Settings > Billing > API credits and claim the credit into the Console organization. Then, on the Console Billing page (platform.claude.com/settings/billing):
- check that the credit shows under "Promotional credits", and note its expiry date (probably the next renewal, 2027-01-10);
- check that auto-reload is off and the purchased balance is $0. Buy nothing.

**2. One-time setup (PowerShell, about 5 minutes).**

```powershell
cd "C:\LLM Projects\Algae_ID\api-jobs\skill-scripts"
py offload_setup.py --init --cycle-day 10 --credit 100 --cap 90
py offload_setup.py --save-key        # paste the Console key at the hidden prompt
py offload_setup.py --register-key
py offload_setup.py --attest          # answer from the Billing page: auto-reload off, purchased 0
py offload_setup.py --install-scripts
py preflight.py --live                # one-token test, a fraction of a cent
```

`--cycle-day 10` is the renewal day recorded in the plan. If claude.ai > Settings > Billing shows a different day, use that one.

After `--live` says READY, look at the Console Billing page once more. The promotional credit should have dropped by a fraction of a cent. That proves the key, the organization and the credit all line up.

**3. Run the three pilots (about 5 minutes).**

```powershell
cd "C:\LLM Projects\Algae_ID\api-jobs"
powershell -ExecutionPolicy Bypass -File api_jobs\run_pilots.ps1
```

It prints the estimate before each pilot, submits the three batches, then waits for each and collects its answers, printing progress every minute. It stops at the first problem. To rerun one pilot, add `-Only code-review`, `-Only tier5` or `-Only habitat`. If NCBI has no BioSample for one of the tier-5 pilot runs, the gather step names it. Swap in a run from `spare_runs.txt` and rerun with `-Only tier5`. Batches already submitted are still waited on and collected before the script stops. If waiting ever times out, the script prints the `collect` command to run later.

**4. Hand the answers back.**
The answers are written to `api_jobs\work\results\`. Say "pilots done" in the project chat. Claude reads that folder on the PC (it's in the approved folder) and checks every answer in the app:

- **Code review** passes if the package 3 review finds items A to D of `research/review/wp3_rev6.review.md` (A: the paralog cap's blind spot and the evidence favouring the old cap; B: `euk_vec` looping in Python; C: unseen unit tests; D: no comparison for T7), and nothing it claims about PRs 27 and 28 turns out to be invented. If it misses two or more of A to D after a prompt fix, the next try is Opus.
- **Tier-5 sorting** passes if the labels match a manual read of the same NCBI text, with exact quotes.
- **Habitat metadata** passes if every value is traceable to its quote, ENVO ids appear only where allowed, empty fields stay `missing`, and the snow-and-ice run's "seawater metagenome" conflict is flagged.

**5. Stop.** Nothing else runs on the API until Dan says go.

## If something stops a job

| What you see | What it means | What to do |
|---|---|---|
| `Preflight failed` | A FAIL line names the cause: no attestation this cycle, a key mismatch, stale prices | Fix that item. A new cycle (after the 10th) needs `--attest` again |
| Exit code 2, budget guard | The job's worst case does not fit under the cap | Shrink the job; never raise the cap above the credit |
| Exit code 3, `credit balance is too low` | The included credit is used up or not claimed | Stop. The job waits for the next cycle. Do not buy credits or move it to the app |
| `The API rejected the key (401)` | Wrong or revoked key | `--save-key` and `--register-key` with the right key |

## After the go-ahead (not Thursday)

The full tier-5 sorting of all 738 runs, as one batch at 50% off. The plan estimates $0.21, worst case $0.33:

```powershell
cd "C:\LLM Projects\Algae_ID\api-jobs"
py api_jobs\ncbi_text.py --table api_jobs\tier5_triage\tier5_runs.csv --runs all --out api_jobs\work\tier5-all
$S = "$HOME\.api-credit-offload\scripts"
py $S\batch_run.py build --job t5-all-20261218 --input-dir api_jobs\work\tier5-all --glob "*.md" `
    --instructions api_jobs\tier5_triage\instructions.md --model haiku --max-tokens 1000
py api_jobs\set_request_params.py --job t5-all-20261218 --thinking off
py $S\batch_run.py submit --job t5-all-20261218
py $S\batch_run.py wait --job t5-all-20261218 --out api_jobs\work\results\t5-all --ext .json
```

Habitat metadata for the pilot's genomes follows the same pattern, once bins exist. It uses `--table` pointing at the pilot shortlist and `--runs` listing the runs behind the HQ and MQ bins, `--max-tokens 3000`, and `set_request_params.py --thinking off`. Code review of a new PR: make an input with `gather_review.py --git-commit <sha>`, then `build` as above with `--model sonnet --max-tokens 16000`, then `py set_request_params.py --job <job> --effort medium`, then `submit`.
