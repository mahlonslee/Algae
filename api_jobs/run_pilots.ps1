<#
Thursday's three API pilots (workflows 6, 3 and 2 of the offload plan), on the Windows PC.

Run from a plain PowerShell window, not from the Claude app, an IDE or a cloud session,
in the folder that holds api_jobs\ and research\ (a clone of the repo, or the copy in
C:\LLM Projects\Algae_ID\api-jobs):

    cd "C:\LLM Projects\Algae_ID\api-jobs"
    powershell -ExecutionPolicy Bypass -File api_jobs\run_pilots.ps1               # all three
    powershell -ExecutionPolicy Bypass -File api_jobs\run_pilots.ps1 -Only tier5   # just one

What it does, per pilot: gather the inputs (NCBI text for tiers 5 and habitat; the
code-review inputs are already in the repo), build one request per input with the
api-credit-offload skill's batch_run.py, and send only the pilot items: by default as
a small Message Batch at 50% off (submit, then wait and collect), or with
-Lane realtime through `batch_run.py pilot` at full price. It never sends a full run:
that waits for Dan's go-ahead.

It never reads, prints or asks for the API key. The skill's scripts read the key that
`offload_setup.py --save-key` stored, and they refuse to run until preflight passes
(credit claimed, key registered, this cycle's Console check done, prices fresh).
#>
param(
    [ValidateSet('all', 'code-review', 'tier5', 'habitat')]
    [string]$Only = 'all',
    # Where offload_setup.py --install-scripts put the skill's scripts
    [string]$Scripts = '',
    [string]$Py = 'py',
    # batch (default): the pilot items go through the Message Batches API at 50% off;
    # most small batches finish within minutes, the limit is 24 hours.
    # realtime: full price, answers at once (batch_run.py pilot).
    [ValidateSet('batch', 'realtime')]
    [string]$Lane = 'batch',
    # A submitted batch job name can't be reused, so the tag includes the time.
    [string]$Tag = (Get-Date -Format 'yyyyMMdd-HHmm')
)
$ErrorActionPreference = 'Stop'

# Join-Path with any number of parts (Windows PowerShell 5.1 takes only two).
function J { $p = $args[0]; for ($i = 1; $i -lt $args.Count; $i++) { $p = Join-Path $p $args[$i] }; $p }

$Here = $PSScriptRoot
$Work = J $Here 'work'
$State = if ($env:OFFLOAD_HOME) { $env:OFFLOAD_HOME } else { J $HOME '.api-credit-offload' }
if (-not $Scripts) { $Scripts = J $State 'scripts' }
$Jobs = J $State 'jobs'

# Clear answers left by an earlier pilot of the same job name, so only this run's are copied.
function Clear-Pilot([string]$Job) {
    $old = J $Jobs $Job 'pilot'
    if (Test-Path $old) { Remove-Item -Recurse -Force $old }
}

# A simple function (no param block) so arguments such as --job reach Python unchanged.
# Errors are judged by the exit code; warnings Python prints to stderr must not stop the run
# (Windows PowerShell 5.1 turns redirected stderr into errors under 'Stop').
function Invoke-Py {
    $ErrorActionPreference = 'Continue'
    & $Py @args
    if ($LASTEXITCODE -ne 0) { throw "Stopped: '$($args[0]) $($args[1])' exited with code $LASTEXITCODE." }
}

# Effort and thinking settings that batch_run.py build does not write.
function Set-Params($p) {
    $extra = @()
    if ($p.Effort) { $extra += @('--effort', $p.Effort) }
    if ($p.Thinking) { $extra += @('--thinking', $p.Thinking) }
    if ($extra) { Invoke-Py (J $Here 'set_request_params.py') --job $p.Job @extra }
}

function Copy-PilotOutputs([string]$Job) {
    $src = J $Jobs $Job 'pilot'
    $dst = J $Work 'results' $Job
    New-Item -ItemType Directory -Force -Path $dst | Out-Null
    Copy-Item -Path (J $src '*') -Destination $dst -Recurse -Force
    Write-Host "Pilot answers copied to $dst" -ForegroundColor Green
}

if (-not (Test-Path (J $Scripts 'batch_run.py'))) {
    throw "The skill's scripts are not in $Scripts. Run offload_setup.py --install-scripts first (README step 3)."
}
if ($env:ANTHROPIC_API_KEY) {
    Write-Warning ("ANTHROPIC_API_KEY is set in this window. The offload scripts do not need it, and " +
        "interactive Claude Code would bill the API instead of the Max plan while it is set. " +
        "Remove it from your environment variables (README, 'Where the key lives').")
}

New-Item -ItemType Directory -Force -Path $Work | Out-Null
$BatchRun = J $Scripts 'batch_run.py'

Write-Host "`n== Preflight ==" -ForegroundColor Cyan
Invoke-Py (J $Scripts 'preflight.py')

# The three pilots. Each entry: job name, heading, gather step (or none), build arguments, item count, extension.
$pilots = @()
if ($Only -in 'all', 'code-review') {
    $pilots += @{ Job = "cr-pilot-$Tag"; Title = 'Workflow 6: code review, 3 items, Sonnet'; Ext = '.md'; N = 3
        Gather = $null
        Inputs = (J $Here 'code_review' 'inputs')
        # Sonnet 5.5 thinks by default and thinking counts against max_tokens: the first pilot
        # (6000 tokens, default effort high) spent them all on thinking and wrote no review.
        Instructions = (J $Here 'code_review' 'instructions.md'); Model = 'sonnet'; MaxTokens = '16000'
        Effort = 'medium' }
}
if ($Only -in 'all', 'tier5') {
    $in = J $Work 'tier5-pilot'
    $pilots += @{ Job = "t5-pilot-$Tag"; Title = 'Workflow 3: tier-5 run sorting, 5 items, Haiku'; Ext = '.json'; N = 5
        Gather = @((J $Here 'ncbi_text.py'), '--table', (J $Here 'tier5_triage' 'tier5_runs.csv'),
            '--runs', (J $Here 'tier5_triage' 'pilot_runs.txt'), '--out', $in)
        Inputs = $in
        # Haiku 5.5 also thinks by default; at 500 tokens one of five first-pilot answers was cut short.
        Instructions = (J $Here 'tier5_triage' 'instructions.md'); Model = 'haiku'; MaxTokens = '1000'
        Thinking = 'off' }
}
if ($Only -in 'all', 'habitat') {
    $in = J $Work 'habitat-pilot'
    $pilots += @{ Job = "hab-pilot-$Tag"; Title = 'Workflow 2: habitat metadata, 4 items, Haiku'; Ext = '.json'; N = 4
        Gather = @((J $Here 'ncbi_text.py'),
            '--table', (J $Here '..' 'research' 'pilot-shortlist' 'algae_pilot_shortlist.csv'),
            '--columns', 'acc,bioproject,biosample,organism,habitat,source,lat_lon,country',
            '--runs', (J $Here 'habitat_metadata' 'pilot_runs.txt'), '--out', $in)
        Inputs = $in
        # At 1500 tokens with thinking on, all four first-pilot answers were cut short.
        Instructions = (J $Here 'habitat_metadata' 'instructions.md'); Model = 'haiku'; MaxTokens = '3000'
        Thinking = 'off' }
}

# Phase 1: gather, build and send each pilot. In the batch lane all three are submitted
# before any waiting, so they process side by side. Phase 2 runs in `finally`, so a batch
# already submitted is still collected if a later pilot's gather or build fails.
$submitted = @()
$missing = @()
try {
    foreach ($p in $pilots) {
        Write-Host "`n== $($p.Title) ($Lane lane) ==" -ForegroundColor Cyan
        if ($Lane -eq 'batch' -and (Test-Path (J $Jobs $p.Job 'state.json'))) {
            Write-Warning "$($p.Job) was already submitted; collecting it instead of sending it again."
            $submitted += $p
            continue
        }
        if ($p.Gather) { $g = $p.Gather; Invoke-Py @g }
        $build = @($BatchRun, 'build', '--job', $p.Job, '--input-dir', $p.Inputs, '--glob', '*.md',
            '--instructions', $p.Instructions, '--model', $p.Model, '--max-tokens', $p.MaxTokens, '--limit', $p.N)
        if ($Lane -eq 'realtime') {
            $build += '--force'  # a pilot-only job may be rebuilt; a submitted batch job never is
            Invoke-Py @build
            Set-Params $p
            Clear-Pilot $p.Job
            Invoke-Py $BatchRun pilot --job $p.Job -n $p.N --ext $p.Ext
            Copy-PilotOutputs $p.Job
        } else {
            Invoke-Py @build
            Set-Params $p
            # --no-pilot only silences the reminder that no real-time pilot was run: this batch is the pilot.
            Invoke-Py $BatchRun submit --job $p.Job --no-pilot
            $submitted += $p
        }
    }
} finally {
    # Phase 2 (batch lane): wait for each submitted batch and collect its answers.
    foreach ($p in $submitted) {
        Write-Host "`n== Waiting for $($p.Job) ==" -ForegroundColor Cyan
        $out = J $Work 'results' $p.Job
        & $Py $BatchRun wait --job $p.Job --out $out --ext $p.Ext --interval 60
        if (-not (Test-Path $out) -or -not (Get-ChildItem -Path $out -File -ErrorAction SilentlyContinue)) {
            $missing += $p
            Write-Warning ("No answers collected for $($p.Job) yet. When it has finished, run: " +
                "$Py `"$BatchRun`" collect --job $($p.Job) --out `"$out`" --ext $($p.Ext)")
        }
    }
}

Write-Host "`n== Done ==" -ForegroundColor Cyan
Invoke-Py (J $Scripts 'ledger.py') status
if ($missing) {
    Write-Warning "Some pilots have no answers yet (see the collect commands above)."
} else {
    Write-Host "Answers are in $(J $Work 'results'). Say 'pilots done' in the project thread for review."
}
Write-Host "Only the pilot items were sent; no full run has been submitted."
