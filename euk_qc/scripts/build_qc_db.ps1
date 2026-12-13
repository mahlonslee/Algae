<#
.SYNOPSIS
  Downloads and builds the reference protein database for euk_qc's DIAMOND step
  ([qc] diamond_db, taxdump and organelle_subjects in pilot.toml).

.DESCRIPTION
  A thin wrapper around `python -m euk_qc build-db` (see euk_qc\README.md,
  "Reference database"). Safe to run again after an interruption: finished
  downloads and steps are skipped. Works in Windows PowerShell 5.1 and 7.

.EXAMPLE
  # See what it would download and how big it gets (a few minutes, about 300 MB)
  .\euk_qc\scripts\build_qc_db.ps1 -PlanOnly

.EXAMPLE
  # The full build (several hours, mostly downloads)
  .\euk_qc\scripts\build_qc_db.ps1 -DbDir 'D:\Algae_Data\db' -Diamond 'C:\bio\bin\diamond.exe'
#>
[CmdletBinding()]
param(
    [string]$DbDir = 'D:\Algae_Data\db',
    [string]$Diamond = 'C:\bio\bin\diamond.exe',
    [string]$Python = 'python',
    [int]$Threads = 0,
    [int]$Jobs = 4,
    [string]$Cache = '',
    [switch]$PlanOnly,
    [switch]$NoEukProt,
    [switch]$Clean,
    [int]$MaxAssemblies = 0,
    [Parameter(ValueFromRemainingArguments = $true)]
    [string[]]$ExtraArgs = @()
)
$ErrorActionPreference = 'Stop'
# PowerShell 5.1 quotes a native argument that ends in '\' badly when it has a space
function Trim-Dir([string]$p) { if ($p.Length -gt 3 -and $p -notmatch ':[\\/]$') { return $p.TrimEnd('\', '/') } return $p }
$DbDir = Trim-Dir $DbDir
if ($Cache) { $Cache = Trim-Dir $Cache }

$repo = (Resolve-Path (Join-Path $PSScriptRoot '..\..')).Path
$src = Join-Path (Join-Path $repo 'euk_qc') 'src'
$sep = [IO.Path]::PathSeparator
if ($env:PYTHONPATH) { $env:PYTHONPATH = "$src$sep$($env:PYTHONPATH)" } else { $env:PYTHONPATH = $src }

if ($Threads -le 0) {
    if ($env:NUMBER_OF_PROCESSORS) { $Threads = [int]$env:NUMBER_OF_PROCESSORS } else { $Threads = 8 }
}

$cmdArgs = @('-m', 'euk_qc', 'build-db', '--out', $DbDir, '--threads', "$Threads", '--jobs', "$Jobs")
if (-not $PlanOnly) {
    if (-not (Get-Command $Diamond -ErrorAction SilentlyContinue)) {
        [Console]::Error.WriteLine("DIAMOND not found at '$Diamond'. Install it first (official Windows build) or pass -Diamond.")
        exit 2
    }
    $cmdArgs += @('--diamond', $Diamond)
}
if ($Cache) { $cmdArgs += @('--cache', $Cache) }
if ($PlanOnly) { $cmdArgs += '--plan-only' }
if ($NoEukProt) { $cmdArgs += '--no-eukprot' }
if ($Clean) { $cmdArgs += '--clean' }
if ($MaxAssemblies -gt 0) { $cmdArgs += @('--max-assemblies', "$MaxAssemblies") }
$cmdArgs += $ExtraArgs

Write-Host "> $Python $($cmdArgs -join ' ')"
if (-not (Get-Command $Python -ErrorAction SilentlyContinue)) {
    [Console]::Error.WriteLine("Python not found: '$Python'. Pass -Python C:\path\to\python.exe.")
    exit 2
}
# DIAMOND writes progress to stderr; under 'Stop', PowerShell 5.1 turns that into a
# terminating error when output is redirected (*> build.log), so relax it for the run
$ErrorActionPreference = 'Continue'
& $Python @cmdArgs
$code = $LASTEXITCODE
$ErrorActionPreference = 'Stop'
if ($null -eq $code) { exit 1 }
if ($code -eq 3) {
    Write-Host 'Some genome downloads failed. Run the same command again to retry them (add --allow-missing to build without them).'
    exit 3
}
if ($code -ne 0) {
    Write-Host "build-db stopped with exit code $code. Fix the cause shown above and run the same command again; it resumes."
    exit $code
}
if (-not $PlanOnly) {
    $db = Join-Path $DbDir 'algae_ref.dmnd'
    Write-Host ''
    Write-Host 'Done. In pilot.toml, [qc]:'
    Write-Host "  diamond_db = '$db'"
    Write-Host "  taxdump = '$(Join-Path $DbDir 'taxdump')'"
    Write-Host "  organelle_subjects = '$(Join-Path $DbDir 'organelle_subjects.tsv')'"
}
exit 0
