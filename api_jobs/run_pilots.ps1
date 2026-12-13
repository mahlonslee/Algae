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
api-credit-offload skill's batch_run.py, then run `batch_run.py pilot`, which sends
those few requests in real time (full price, a few cents in total) and writes the
answers. It never submits a full batch: that waits for Dan's go-ahead.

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
    [string]$Tag = (Get-Date -Format 'yyyyMMdd')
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

if ($Only -in 'all', 'code-review') {
    $job = "cr-pilot-$Tag"
    Write-Host "`n== Workflow 6: code review, 3 items, Sonnet ==" -ForegroundColor Cyan
    Invoke-Py $BatchRun build --job $job --force `
        --input-dir (J $Here 'code_review' 'inputs') --glob '*.md' `
        --instructions (J $Here 'code_review' 'instructions.md') `
        --model sonnet --max-tokens 6000
    Clear-Pilot $job
    Invoke-Py $BatchRun pilot --job $job -n 3 --ext .md
    Copy-PilotOutputs $job
}

if ($Only -in 'all', 'tier5') {
    $job = "t5-pilot-$Tag"
    $inputs = J $Work 'tier5-pilot'
    Write-Host "`n== Workflow 3: tier-5 run sorting, 5 items, Haiku ==" -ForegroundColor Cyan
    Invoke-Py (J $Here 'ncbi_text.py') `
        --table (J $Here 'tier5_triage' 'tier5_runs.csv') `
        --runs (J $Here 'tier5_triage' 'pilot_runs.txt') --out $inputs
    Invoke-Py $BatchRun build --job $job --force `
        --input-dir $inputs --glob '*.md' `
        --instructions (J $Here 'tier5_triage' 'instructions.md') `
        --model haiku --max-tokens 500
    Clear-Pilot $job
    Invoke-Py $BatchRun pilot --job $job -n 5 --ext .json
    Copy-PilotOutputs $job
}

if ($Only -in 'all', 'habitat') {
    $job = "hab-pilot-$Tag"
    $inputs = J $Work 'habitat-pilot'
    Write-Host "`n== Workflow 2: habitat metadata, 4 items, Haiku ==" -ForegroundColor Cyan
    Invoke-Py (J $Here 'ncbi_text.py') `
        --table (J $Here '..' 'research' 'pilot-shortlist' 'algae_pilot_shortlist.csv') `
        --columns 'acc,bioproject,biosample,organism,habitat,source,lat_lon,country' `
        --runs (J $Here 'habitat_metadata' 'pilot_runs.txt') --out $inputs
    Invoke-Py $BatchRun build --job $job --force `
        --input-dir $inputs --glob '*.md' `
        --instructions (J $Here 'habitat_metadata' 'instructions.md') `
        --model haiku --max-tokens 1500
    Clear-Pilot $job
    Invoke-Py $BatchRun pilot --job $job -n 4 --ext .json
    Copy-PilotOutputs $job
}

Write-Host "`n== Done ==" -ForegroundColor Cyan
Invoke-Py (J $Scripts 'ledger.py') status
Write-Host "Next: send the folders under $(J $Work 'results') back in the project thread for review."
Write-Host "No full batch has been submitted."
