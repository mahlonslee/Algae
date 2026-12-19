<#
Second pass on the doubtful tier-5 runs (Haiku's other_protist and unclear) with Sonnet and the fixed prompt.
Run from "C:\LLM Projects\Algae_ID\api-jobs" in a plain PowerShell window:
    powershell -ExecutionPolicy Bypass -File api_jobs\tier5_recheck\run_recheck.ps1 -Pilot   # 5 runs first
    powershell -ExecutionPolicy Bypass -File api_jobs\tier5_recheck\run_recheck.ps1          # all 305
Batch lane (50% off), Sonnet 5.5 at effort low, max_tokens 3000. Never reads or prints the API key.
#>
param([switch]$Pilot, [string]$List = '', [string]$Py = 'py', [string]$Tag = (Get-Date -Format 'yyyyMMdd-HHmm'))
$ErrorActionPreference = 'Stop'
function J { $p = $args[0]; for ($i = 1; $i -lt $args.Count; $i++) { $p = Join-Path $p $args[$i] }; $p }
function Invoke-Py {
    $ErrorActionPreference = 'Continue'
    & $Py @args
    if ($LASTEXITCODE -ne 0) { throw "Stopped: '$($args[0]) $($args[1])' exited with code $LASTEXITCODE." }
}
$Here = $PSScriptRoot
$Jobs = J $Here '..'
$Work = J $Jobs 'work'
$State = if ($env:OFFLOAD_HOME) { $env:OFFLOAD_HOME } else { J $HOME '.api-credit-offload' }
$S = J $State 'scripts'
$name = if ($List) { [IO.Path]::GetFileNameWithoutExtension($List) -replace '_runs$','' } elseif ($Pilot) { 'pilot' } else { 'all' }
$list = if ($List) { J $Here $List } else { J $Here ($(if ($Pilot) { 'pilot_runs.txt' } else { 'recheck_runs.txt' })) }
$in = J $Work "tier5-recheck-$name"
$job = "t5re-$name-$Tag"

Invoke-Py (J $S 'preflight.py')
New-Item -ItemType Directory -Force -Path $in | Out-Null
$n = 0
foreach ($r in Get-Content $list) {
    $r = $r.Trim(); if (-not $r) { continue }
    $src = J $Work 'tier5-all' "$r.md"
    if (-not (Test-Path $src)) { throw "Missing input $src (run the full tier-5 gather first)." }
    Copy-Item $src $in -Force; $n++
}
Write-Host "Copied $n inputs to $in"
Invoke-Py (J $S 'batch_run.py') build --job $job --input-dir $in --glob '*.md' `
    --instructions (J $Jobs 'tier5_triage' 'instructions_v2.md') --model sonnet --max-tokens 3000
Invoke-Py (J $Jobs 'set_request_params.py') --job $job --effort low
Invoke-Py (J $S 'batch_run.py') submit --job $job --no-pilot
$out = J $Work 'results' $job
# Copy the cost lines into the results folder so they can be read back without the
# ledger folder (which also holds the key file). Only script output goes in; never the key.
New-Item -ItemType Directory -Force -Path $out | Out-Null
$report = J $out '_run_report.txt'
$ErrorActionPreference = 'Continue'
& $Py (J $S 'batch_run.py') wait --job $job --out $out --ext .json --interval 60 2>&1 | ForEach-Object { "$_" } | Tee-Object -FilePath $report -Append
& $Py (J $S 'ledger.py') status 2>&1 | ForEach-Object { "$_" } | Tee-Object -FilePath $report -Append
# Latest credit status in one fixed place, overwritten each run.
Get-Content $report | Select-Object -Last 40 | Set-Content (J $Work 'results' '_credit_status.txt')
# Written last: its presence means the job has finished and every answer is collected.
"finished $(Get-Date -Format 'yyyy-MM-dd HH:mm') job $job" | Set-Content (J $out '_done.txt')
Write-Host "Answers are in $out"
