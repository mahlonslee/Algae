<#
.SYNOPSIS
  Resumable driver for everything queued on the PC before and through the first pilot batch.
  The order and the reasons are in pc_runbook\README.md. Native Windows only (Windows PowerShell 5.1 or PowerShell 7).

.DESCRIPTION
  Runs the steps in order and remembers each finished one in work\runbook\done\. Run the same command
  again after a crash, a restart or a stop at a checkpoint: finished steps are skipped and the cut-off
  step is redone. Long test matrices remember each run separately, and an assembly cut off half way
  is redone from scratch.

  The driver stops (exit code 2) at checkpoints that need Dan: the package 3 merge, the package 4
  review, missing databases, a failed exit test or a failed control. What to do next is printed and
  written to work\runbook\NEXT.txt.

.EXAMPLE
  cd "C:\LLM Projects\Algae_ID\Algae\pc_runbook"
  powershell -ExecutionPolicy Bypass -File .\run_pc.ps1 -List
  powershell -ExecutionPolicy Bypass -File .\run_pc.ps1 -Track prep -NcbiEmail you@example.org
  powershell -ExecutionPolicy Bypass -File .\run_pc.ps1 -Track solver -MergeFixApproved
  powershell -ExecutionPolicy Bypass -File .\run_pc.ps1                       # everything, in order
  powershell -ExecutionPolicy Bypass -File .\run_pc.ps1 -From wp4-tests       # redo from a step
#>
[CmdletBinding()]
param(
    [ValidateSet('all', 'solver', 'prep', 'pilot')][string]$Track = 'all',
    [string]$Step,                     # run only this step
    [string]$From,                     # forget this step and every later one of the same track, then run
    [switch]$List,                     # show the steps and which are done, then stop
    [switch]$MergeFixApproved,         # package 3 review items A to D passed: merge algae/wp3-merge
    [switch]$Wp4ReviewPassed,          # the independent review of package 4 passed: merge algae/wp4-ceiling
    [string]$NcbiEmail = $env:NCBI_EMAIL,     # NCBI asks for a contact e-mail (rbcL download)
    [string]$NcbiApiKey = $env:NCBI_API_KEY,  # optional, about 3x faster
    [int]$Threads = 24,                # solver tests and the pilot
    [int]$PrepThreads = 8,             # side jobs (calibration, sketches) that may overlap the solver tests
    [string]$Root = 'C:\LLM Projects\Algae_ID',
    [string]$Data = 'D:\Algae_Data'
)

$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'
$SEP = [System.IO.Path]::PathSeparator

# ---------------------------------------------------------------- paths
$MR = Join-Path $Root 'mag-research'                       # the solver repo (local, no remote)
$AL = Split-Path -Parent $PSScriptRoot                      # this repo (mahlonslee/Algae)
$PY = Join-Path $Root '.venv\Scripts\python.exe'
$W = Join-Path $Root 'work\runbook'
$DONE = Join-Path $W 'done'
$LOGS = Join-Path $W 'logs'
$LOCKS = Join-Path $W 'locks'
$BIO = 'C:\bio'
$BIOBIN = 'C:\bio\bin'
$DB = Join-Path $Data 'db'
$REFS = Join-Path $DB 'marker_refs'
$CALIB = Join-Path $DB 'calib_rbcL'
$HOSTDIR = Join-Path $DB 'host'
$PILOT_TOML = Join-Path $AL 'pilot_runner\pilot.toml'
$PATCH = Join-Path $PSScriptRoot 'patches\wp4_ceiling.patch'
$BUSCO = "$($Data -replace '\\','/')/busco"
$BD = "euk_busco_dirs=$BUSCO/x_eukaryota/eukaryota_odb12.2,$BUSCO/x_chlorophyta/chlorophyta_odb12.2,$BUSCO/x_stramenopiles/stramenopiles_odb12.2"
$ALG = @('--algae', '--set', 'euk_markers=true', '--set', $BD)
$WP4_SUBJECT = 'Package 4: evidence-gated eukaryote ceiling'
foreach ($d in $W, $DONE, $LOGS, $LOCKS) { New-Item -ItemType Directory -Force $d | Out-Null }

# ---------------------------------------------------------------- helpers
class GateStop : System.Exception { GateStop([string]$m) : base($m) {} }

function Say([string]$msg, [string]$color = 'Cyan') {
    $line = "[$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')] $msg"
    Write-Host $line -ForegroundColor $color
    Add-Content -LiteralPath (Join-Path $LOGS 'runbook.log') -Value $line -Encoding UTF8
}

function Gate([string]$msg) {
    # Stop here for Dan. NEXT.txt keeps the instructions.
    Set-Content -LiteralPath (Join-Path $W 'NEXT.txt') -Value $msg -Encoding UTF8
    throw [GateStop]::new($msg)
}

function Marker([string]$name) { Join-Path $DONE (($name -replace '[\\/:*?"<>| ]', '_') + '.json') }
function Test-Done([string]$name) { Test-Path -LiteralPath (Marker $name) }
function Set-Done([string]$name, $info = @{}) {
    $o = @{ step = $name; finished = (Get-Date -Format s); info = $info }
    $tmp = (Marker $name) + '.tmp'
    $o | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $tmp -Encoding UTF8
    Move-Item -LiteralPath $tmp -Destination (Marker $name) -Force
}
function Get-DoneInfo([string]$name) {
    if (Test-Done $name) { (Get-Content -LiteralPath (Marker $name) -Raw | ConvertFrom-Json).info } else { $null }
}

function Invoke-Native {
    # Run a program, show and log its output, return its exit code. Never throws on stderr.
    param([string]$Exe, [string[]]$ArgList = @(), [string]$Log, [string]$Cwd)
    Add-Content -LiteralPath $Log -Value "`r`n>>> $(Get-Date -Format s) [$Cwd] $Exe $($ArgList -join ' ')" -Encoding UTF8
    if ($Cwd) { Push-Location -LiteralPath $Cwd }
    $old = $ErrorActionPreference; $ErrorActionPreference = 'Continue'
    try {
        & $Exe @ArgList 2>&1 | ForEach-Object {
            $s = "$_"; Write-Host $s; Add-Content -LiteralPath $Log -Value $s -Encoding UTF8
        }
        $code = $LASTEXITCODE
    } finally {
        $ErrorActionPreference = $old
        if ($Cwd) { Pop-Location }
    }
    return $code
}

function Must {
    param([string]$Exe, [string[]]$ArgList = @(), [string]$Log, [string]$Cwd, [string]$What)
    $c = Invoke-Native -Exe $Exe -ArgList $ArgList -Log $Log -Cwd $Cwd
    if ($c -ne 0) { throw "$What failed (exit code $c); see $Log" }
}

function GitRun([string]$repo, [string[]]$a) {
    $old = $ErrorActionPreference; $ErrorActionPreference = 'Continue'
    try { $out = & git.exe -C $repo @a 2>&1 | ForEach-Object { "$_" }; $code = $LASTEXITCODE }
    finally { $ErrorActionPreference = $old }
    return @{ code = $code; out = ($out -join "`n").Trim() }
}

function Use-Lock([string]$name) {
    # One window per step. Windows releases the lock when this process ends, so it never goes stale.
    $p = Join-Path $LOCKS "$name.lock"
    try { return [System.IO.File]::Open($p, 'OpenOrCreate', 'ReadWrite', 'None') }
    catch { throw "step $name is already running in another window (lock $p)" }
}

function Set-SolverEnv {
    $c = Join-Path $MR 'crates'
    $env:PYTHONPATH = Join-Path $MR 'python'
    $env:BM_CRATES = $c
    $env:BM_BM_SCG_M4 = Join-Path $c 'bm-scg-m4\target\release\bm-scg.exe'
    $env:BM_ONEPHASE_LIB = Join-Path $c 'bm-onephase\target\release\bm_onephase.dll'
    $env:BM_SCRATCH_DIR = Join-Path $Root 'work\tiers\scratch'
    $env:BM_SCG_PFAM_HMM = Join-Path $Data 'markers\pfam_prok.hmm.gz'
    $env:BM_SCG_TIGR_HMM = Join-Path $Data 'markers\tigrfam_prok.hmm.gz'
    $env:PYTHONIOENCODING = 'utf-8'
}

function Set-AlgaeEnv([string]$pkgSrc) {
    $env:PYTHONPATH = $pkgSrc
    $env:PYTHONIOENCODING = 'utf-8'
    $env:PATH = "$BIOBIN$SEP$(Get-MafftDir)$SEP$env:PATH"
}

function Get-MafftDir {
    $m = Get-ChildItem -LiteralPath "$BIO\mafft" -Recurse -Filter mafft.bat -ErrorAction SilentlyContinue | Select-Object -First 1
    if ($m) { $m.DirectoryName } else { '' }
}

function Build-Crates([string]$log) {
    # Same environment as build_windows.ps1. Incremental: crates already built take seconds.
    $lib = Join-Path $Root 'vcpkg\installed\x64-windows-static-md\lib'
    $env:LIBDEFLATE_LIB_DIR = $lib; $env:ZLIB_LIB_DIR = $lib
    $env:PATH = "$env:USERPROFILE\.cargo\bin$SEP$env:PATH${SEP}C:\Program Files\Git\usr\bin"
    foreach ($c in 'bm-graph', 'bm-scg-m4', 'bm-onephase') {
        $m = Join-Path $MR "crates\$c\Cargo.toml"
        Must -Exe 'cargo' -ArgList @('build', '--release', '--manifest-path', $m) -Log $log -What "cargo build $c"
    }
    Must -Exe 'cargo' -ArgList @('test', '--release', '--manifest-path', (Join-Path $MR 'crates\bm-onephase\Cargo.toml')) -Log $log -What 'cargo test bm-onephase'
}

function Assert-CleanTree([string]$repo) {
    $s = GitRun $repo @('status', '--porcelain', '--untracked-files=no')
    if ($s.out) { Gate "The solver repo has uncommitted changes:`n$($s.out)`nCommit or stash them (another session may still be working there), then run this again." }
}

function Current-Branch { (GitRun $MR @('rev-parse', '--abbrev-ref', 'HEAD')).out }

function Run-Tier {
    # One solver test run through tools\algae\run_tiers.py, remembered as its own sub-step.
    param([string]$StepName, [string]$Label, [string]$Tier, [string[]]$Extra = @())
    $key = "${StepName}__${Label}__${Tier}"
    if (Test-Done $key) { Say "  $Label ${Tier}: done before" 'DarkGray'; return }
    $asmDir = Join-Path $Root "work\tiers\$Tier\asm"
    $started = "asm_started__$Tier"
    $args2 = @((Join-Path $MR 'tools\algae\run_tiers.py'), '--label', $Label, '--tiers', $Tier, '--threads', "$Threads")
    if (-not (Test-Path -LiteralPath (Join-Path $asmDir 'unitig_graph.gfa'))) {
        Set-Done $started            # an assembly is about to start
    } elseif ((Test-Done $started) -and -not (Test-Done "asm_ok__$Tier")) {
        Say "  ${Tier}: the last assembly was cut off; assembling again" 'Yellow'
        $args2 += '--fresh-assembly'
    }
    if ($Extra.Count) { $args2 += '--'; $args2 += $Extra }
    Say "  $Label $Tier $($Extra -join ' ')"
    Set-SolverEnv
    $log = Join-Path $LOGS "$StepName.log"
    Must -Exe $PY -ArgList $args2 -Log $log -Cwd $MR -What "run_tiers $Label $Tier"
    Set-Done "asm_ok__$Tier"
    Set-Done $key @{ label = $Label; tier = $Tier; extra = ($Extra -join ' ') }
}

function Ensure-Pytest([string]$log) {
    $c = Invoke-Native -Exe $PY -ArgList @('-m', 'pytest', '--version') -Log $log
    if ($c -ne 0) { Must -Exe $PY -ArgList @('-m', 'pip', 'install', 'pytest') -Log $log -What 'pip install pytest' }
}

function Download([string]$url, [string]$dest, [string]$log) {
    if (Test-Path -LiteralPath $dest) { return }
    New-Item -ItemType Directory -Force (Split-Path -Parent $dest) | Out-Null
    Must -Exe 'curl.exe' -ArgList @('-fL', '--retry', '5', '-C', '-', '-o', "$dest.part", $url) -Log $log -What "download $url"
    Move-Item -LiteralPath "$dest.part" -Destination $dest -Force
}

function With-LowPriority([scriptblock]$body) {
    # Child processes inherit BelowNormal, so side jobs give way to solver tests in another window.
    $p = Get-Process -Id $PID; $old = $p.PriorityClass
    $p.PriorityClass = 'BelowNormal'
    try { & $body } finally { $p.PriorityClass = $old }
}

function Read-Choice {
    $f = Join-Path $W 'wp4_choice.json'
    if (-not (Test-Path -LiteralPath $f)) { throw "no $f yet: run step wp4-evaluate" }
    Get-Content -LiteralPath $f -Raw | ConvertFrom-Json
}

# Keep the PC awake while this window works (the pilot runner does the same for itself).
Add-Type -Namespace RB -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f);' -ErrorAction SilentlyContinue
try { [void][RB.Power]::SetThreadExecutionState([uint32]2147483649) } catch { Write-Host 'note: could not ask Windows to stay awake' }

# ================================================================ steps
$Steps = New-Object System.Collections.ArrayList

function Add-Step([string]$name, [string]$track, [string]$desc, [scriptblock]$run, [switch]$Always) {
    [void]$Steps.Add([pscustomobject]@{ Name = $name; Track = $track; Desc = $desc; Run = $run; Always = [bool]$Always })
}

# ---------------- common
Add-Step 'preflight' 'common' 'Check Python, git, cargo, folders, BUSCO sets, free space' -Always {
    $log = Join-Path $LOGS 'preflight.log'
    if (-not (Test-Path -LiteralPath $PY)) { throw "solver Python not found: $PY" }
    $v = (& $PY -c "import sys;print('%d.%d'%sys.version_info[:2])").Trim()
    if ([version]$v -lt [version]'3.11') { throw "Python $v in $PY; the pilot runner needs 3.11 or newer" }
    if (-not (Get-Command git -ErrorAction SilentlyContinue)) { throw 'git is not on PATH' }
    if (-not (Test-Path -LiteralPath (Join-Path $MR '.git'))) { throw "solver repo not found: $MR" }
    foreach ($b in 'x_eukaryota\eukaryota_odb12.2', 'x_chlorophyta\chlorophyta_odb12.2', 'x_stramenopiles\stramenopiles_odb12.2') {
        if (-not (Test-Path -LiteralPath (Join-Path $Data "busco\$b"))) { throw "BUSCO set missing: $Data\busco\$b" }
    }
    foreach ($h in 'pfam_prok.hmm.gz', 'tigrfam_prok.hmm.gz') {
        if (-not (Test-Path -LiteralPath (Join-Path $Data "markers\$h"))) { throw "marker HMM missing: $Data\markers\$h" }
    }
    $dq = ''
    try { $dq = (Split-Path -Qualifier $Data).TrimEnd(':') } catch { }
    foreach ($d in @(@{ n = 'C'; gb = 150 }, @{ n = $dq; gb = 300 })) {
        if (-not $d.n) { continue }
        $drive = Get-PSDrive $d.n -ErrorAction SilentlyContinue
        if (-not $drive) { Say "  drive $($d.n): not found" 'Yellow'; continue }
        $free = [math]::Round($drive.Free / 1GB)
        if ($free -lt $d.gb) { Say "  warning: only $free GB free on $($d.n): (the pilot estimate asks for $($d.gb) GB)" 'Yellow' }
        else { Say "  $($d.n): $free GB free" }
    }
    Say "  Python $v, solver repo on branch $(Current-Branch), Algae repo at $AL"
}

Add-Step 'algae-repo' 'common' 'Update this repo (git pull) so the runbook, patch and pilot code are current' -Always {
    $log = Join-Path $LOGS 'algae-repo.log'
    $s = GitRun $AL @('status', '--porcelain', '--untracked-files=no')
    if ($s.out) { Say "  local changes in $AL; not pulling" 'Yellow'; return }
    $r = GitRun $AL @('pull', '--ff-only')
    Add-Content -LiteralPath $log -Value $r.out -Encoding UTF8
    if ($r.code -ne 0) { Say "  git pull failed (offline?); carrying on with what is here: $($r.out)" 'Yellow' }
    Say "  Algae repo at $((GitRun $AL @('log', '-1', '--format=%h %s')).out)"
}

# ---------------- solver track: package 3 merge, package 4
Add-Step 'merge-fix' 'solver' 'Merge algae/wp3-merge (package 3 with review items A to D) into windows-port, rebuild' {
    $log = Join-Path $LOGS 'merge-fix.log'
    $anc = GitRun $MR @('merge-base', '--is-ancestor', 'algae/wp3-merge', 'windows-port')
    if ($anc.code -eq 0) {
        Say '  algae/wp3-merge is already in windows-port'
    } else {
        if (-not $MergeFixApproved) {
            Gate ("Package 3 is not merged yet. Wait until the review of items A to D passes (thread `"Adapt Xu's genome pipeline for algae`"), " +
                  "then run again with -MergeFixApproved. Nothing was changed.")
        }
        Assert-CleanTree $MR
        $r = GitRun $MR @('checkout', 'windows-port'); if ($r.code) { throw "git checkout windows-port: $($r.out)" }
        $r = GitRun $MR @('merge', '--no-ff', '-m', 'Merge algae/wp3-merge: package 3 eukaryote markers (review items A to D closed)', 'algae/wp3-merge')
        Add-Content -LiteralPath $log -Value $r.out -Encoding UTF8
        if ($r.code) {
            GitRun $MR @('merge', '--abort') | Out-Null
            Gate "The merge of algae/wp3-merge into windows-port had conflicts and was undone:`n$($r.out)`nResolve it by hand (or ask the package 3 thread), then run again."
        }
    }
    $r = GitRun $MR @('checkout', 'windows-port'); if ($r.code) { throw "git checkout windows-port: $($r.out)" }
    Build-Crates $log
    $run = Get-Content -LiteralPath (Join-Path $MR 'python\opus_onephase\run.py') -Raw
    if ($run -notmatch 'euk_markers\s*=\s*True') {
        Say '  note: run.py does not seem to turn euk_markers on in --algae; every run here sets it explicitly anyway' 'Yellow'
    }
    @{ windows_port = (GitRun $MR @('rev-parse', '--short', 'windows-port')).out }
}

Add-Step 'wp4-branch' 'solver' 'Branch algae/wp4-ceiling; add test tiers T4d, T5e, T9; extract A. thaliana chromosome 1' {
    $log = Join-Path $LOGS 'wp4-branch.log'
    Assert-CleanTree $MR
    $have = GitRun $MR @('rev-parse', '--verify', '--quiet', 'refs/heads/algae/wp4-ceiling')
    if ($have.code -eq 0) { $r = GitRun $MR @('checkout', 'algae/wp4-ceiling') }
    else { $r = GitRun $MR @('checkout', '-b', 'algae/wp4-ceiling', 'windows-port') }
    if ($r.code) { throw "git checkout: $($r.out)" }
    $chr1 = Join-Path $Data 'sim\athaliana_chr1.fna.gz'
    if (-not (Test-Path -LiteralPath $chr1)) {
        $src = Join-Path $Data 'refs\athaliana\GCF_000001735.4_TAIR10.1_genomic.fna.gz'
        $code = @'
import gzip, os, sys
src, dst = sys.argv[1], sys.argv[2]
n = 0
with gzip.open(src, "rt") as i, gzip.open(dst + ".part", "wt", newline="\n") as o:
    for line in i:
        if line.startswith(">"):
            n += 1
            if n == 2:
                break
            print("first sequence:", line.strip())
        o.write(line)
os.replace(dst + ".part", dst)
'@
        Must -Exe $PY -ArgList @('-c', $code, $src, $chr1) -Log $log -What 'extract A. thaliana chromosome 1'
    }
    $merge = @'
import json, sys
tiers, new = sys.argv[1], sys.argv[2]
cfg = json.load(open(tiers, encoding="utf-8"))
add = json.load(open(new, encoding="utf-8"))
added = [k for k in add if k not in cfg]
for k in added:
    cfg[k] = add[k]
if added:
    with open(tiers, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(cfg, fh, indent=1)
        fh.write("\n")
print("added:", " ".join(added) or "none")
'@
    $tj = Join-Path $MR 'tools\algae\tiers.json'
    Must -Exe $PY -ArgList @('-c', $merge, $tj, (Join-Path $PSScriptRoot 'wp4_tiers.json')) -Log $log -What 'add the package 4 tiers'
    $st = GitRun $MR @('status', '--porcelain', 'tools/algae/tiers.json')
    if ($st.out) {
        GitRun $MR @('add', 'tools/algae/tiers.json') | Out-Null
        $r = GitRun $MR @('commit', '-m', 'Add package 4 test tiers T4d (depth stress), T5e (equal-depth host) and T9 (marker-poor soup)')
        if ($r.code) { throw "git commit: $($r.out)" }
    }
    @{ head = (GitRun $MR @('rev-parse', '--short', 'HEAD')).out }
}

Add-Step 'wp4-baseline' 'solver' 'Package 3 baseline runs before the patch (about half a day; new tiers assemble here)' {
    $log = Join-Path $LOGS 'wp4-baseline.log'
    if ((Current-Branch) -ne 'algae/wp4-ceiling') { $r = GitRun $MR @('checkout', 'algae/wp4-ceiling'); if ($r.code) { throw $r.out } }
    $am = GitRun $MR @('log', '-1', '--format=%s')
    if ($am.out -like "$WP4_SUBJECT*") { throw 'the package 4 patch is already applied; the baseline must run before it (use -From wp4-branch after resetting the branch)' }
    Build-Crates $log
    Set-SolverEnv
    Ensure-Pytest $log
    Must -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'unit_tests.py'), '--python-dir', (Join-Path $MR 'python'), '--out', (Join-Path $W 'wp4_unit_base.txt')) -Log $log -What 'unit tests (baseline)'
    foreach ($t in 'T6', 'T6s') { Run-Tier 'wp4-baseline' 'wp4_base_off' $t }
    foreach ($t in 'T1', 'T2', 'T3a', 'T3b', 'T3s', 'T5') { Run-Tier 'wp4-baseline' 'wp4_base_algae45' $t ($ALG + @('--set', 'max_genome_bp_euk=45e6')) }
    foreach ($t in 'T1', 'T2', 'T3a', 'T3b', 'T3s', 'T4', 'T5', 'T5e', 'T9', 'T7') { Run-Tier 'wp4-baseline' 'wp4_base_algae' $t $ALG }
}

Add-Step 'wp4-apply' 'solver' 'Apply research/package4/wp4_ceiling.patch with git am -3, rebuild (ABI 9), cargo test' {
    $log = Join-Path $LOGS 'wp4-apply.log'
    if ((Current-Branch) -ne 'algae/wp4-ceiling') { $r = GitRun $MR @('checkout', 'algae/wp4-ceiling'); if ($r.code) { throw $r.out } }
    $subj = (GitRun $MR @('log', '-1', '--format=%s')).out
    if ($subj -notlike "$WP4_SUBJECT*") {
        Assert-CleanTree $MR
        $r = GitRun $MR @('am', '-3', $PATCH)
        Add-Content -LiteralPath $log -Value $r.out -Encoding UTF8
        if ($r.code) {
            GitRun $MR @('am', '--abort') | Out-Null
            Gate ("git am -3 could not apply the package 4 patch and was undone:`n$($r.out)`n" +
                  "The likely spot is euk_merge_terms / EukMatrix::terms (review items A and B touch nearby lines); the change there " +
                  "is small: return a third value, confirmed. Ask the package 4 thread for a rebased patch, then run again.")
        }
    }
    Build-Crates $log
    @{ head = (GitRun $MR @('rev-parse', '--short', 'HEAD')).out }
}

Add-Step 'wp4-tests' 'solver' 'Package 4 tests S1-S4, P1-P5, M1, M2 at 150 and 200 Mb (about 2 days, unattended)' {
    $log = Join-Path $LOGS 'wp4-tests.log'
    if ((Current-Branch) -ne 'algae/wp4-ceiling') { $r = GitRun $MR @('checkout', 'algae/wp4-ceiling'); if ($r.code) { throw $r.out } }
    if ((GitRun $MR @('log', '-1', '--format=%s')).out -notlike "$WP4_SUBJECT*") { throw 'the package 4 patch is not the last commit on algae/wp4-ceiling' }
    Set-SolverEnv
    Ensure-Pytest $log
    if (-not (Test-Done 'wp4-tests__unit')) {
        Must -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'unit_tests.py'), '--python-dir', (Join-Path $MR 'python'), '--out', (Join-Path $W 'wp4_unit_new.txt')) -Log $log -What 'unit tests (package 4)'
        Set-Done 'wp4-tests__unit'
    }
    # S: nothing changes by accident
    foreach ($t in 'T6', 'T6s') { Run-Tier 'wp4-tests' 'wp4_S1_off' $t }
    foreach ($t in 'T1', 'T2', 'T3a', 'T3b', 'T3s', 'T5') { Run-Tier 'wp4-tests' 'wp4_S2' $t ($ALG + @('--set', 'max_genome_bp_euk_pos=45e6')) }
    # P: the ceiling does its job (P1 and P2 also at 45 and 80 Mb, recorded only)
    foreach ($v in 45, 80, 150, 200) {
        foreach ($t in 'T4', 'T5') { Run-Tier 'wp4-tests' "wp4_pos$v" $t ($ALG + @('--set', "max_genome_bp_euk_pos=${v}e6")) }
    }
    foreach ($v in 150, 200) {
        foreach ($t in 'T5e', 'T9', 'T1', 'T2', 'T3a', 'T3b', 'T3s') { Run-Tier 'wp4-tests' "wp4_pos$v" $t ($ALG + @('--set', "max_genome_bp_euk_pos=${v}e6")) }
    }
    # S3: Python against Rust (compared with the wp4_pos150 rows)
    foreach ($t in 'T1', 'T3a', 'T4') { Run-Tier 'wp4-tests' 'wp4_S3_py' $t ($ALG + @('--set', 'max_genome_bp_euk_pos=150e6', '--backend', 'python')) }
    # M1: depth stress, about 7 Gbp (M2 reuses the T4 rows above)
    foreach ($v in 150, 200) { Run-Tier 'wp4-tests' "wp4_pos$v" 'T4d' ($ALG + @('--set', "max_genome_bp_euk_pos=${v}e6")) }
}

Add-Step 'wp4-evaluate' 'solver' 'Score every test, pick 150 or 200 Mb by the plan rule, check the exit test' {
    $log = Join-Path $LOGS 'wp4-evaluate.log'
    $out = Join-Path $W 'wp4_results.md'
    $c = Invoke-Native -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'wp4_check.py'), '--repo', $MR,
        '--unit-base', (Join-Path $W 'wp4_unit_base.txt'), '--unit-new', (Join-Path $W 'wp4_unit_new.txt'), '--out', $out) -Log $log
    if ($c -eq 2) { throw "some package 4 runs are missing; see $out (run -From wp4-tests to redo them)" }
    $ch = Read-Choice
    if ($c -ne 0) {
        Gate ("The package 4 exit test FAILED at $($ch.value) Mb. Results: $out`n" +
              "Per the plan, stop here: do not merge package 4. Post wp4_results.md to the package 4 thread. " +
              "The pilot can still run on windows-port without package 4 (blunt 150 Mb cap) only if Dan decides so.")
    }
    Say "  exit test PASS; chosen value $($ch.value) Mb" 'Green'
    @{ value = $ch.value }
}

Add-Step 'wp4-h1' 'solver' 'Hold-out H1: T7 diploid diatom once, at the chosen value' {
    $log = Join-Path $LOGS 'wp4-h1.log'
    $v = (Read-Choice).value
    Run-Tier 'wp4-h1' "wp4_h1_$v" 'T7' ($ALG + @('--set', "max_genome_bp_euk_pos=${v}e6"))
    $c = Invoke-Native -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'wp4_check.py'), '--repo', $MR, '--h1', "$v", '--out', (Join-Path $W 'wp4_h1.md')) -Log $log
    if ($c -ne 0) { Gate "H1 failed at $v Mb (T7 moved more than 0.5 points). See $W\wp4_h1.md. Do not merge package 4; post it to the package 4 thread." }
}

Add-Step 'wp4-finish' 'solver' 'Write the chosen value into --algae, commit the results, export the review bundle' {
    $log = Join-Path $LOGS 'wp4-finish.log'
    if ((Current-Branch) -ne 'algae/wp4-ceiling') { $r = GitRun $MR @('checkout', 'algae/wp4-ceiling'); if ($r.code) { throw $r.out } }
    $v = (Read-Choice).value
    $runpy = Join-Path $MR 'python\opus_onephase\run.py'
    $txt = [System.IO.File]::ReadAllText($runpy)
    $old = 'P.max_genome_bp_euk, P.max_genome_bp_euk_pos = 45e6, 150e6'
    if ($v -eq 200 -and $txt.Contains($old)) {
        if (([regex]::Matches($txt, [regex]::Escape($old))).Count -ne 1) { throw "expected one '$old' in run.py" }
        [System.IO.File]::WriteAllText($runpy, $txt.Replace($old, 'P.max_genome_bp_euk, P.max_genome_bp_euk_pos = 45e6, 200e6'))
        GitRun $MR @('add', 'python/opus_onephase/run.py') | Out-Null
    }
    $res = Join-Path $MR 'results\wp4_results.md'
    Copy-Item -LiteralPath (Join-Path $W 'wp4_results.md') -Destination $res -Force
    Add-Content -LiteralPath $res -Value ("`n" + (Get-Content -LiteralPath (Join-Path $W 'wp4_h1.md') -Raw)) -Encoding UTF8
    GitRun $MR @('add', 'results/wp4_results.md') | Out-Null
    $st = GitRun $MR @('diff', '--cached', '--name-only')
    if ($st.out) {
        $r = GitRun $MR @('commit', '-m', "Package 4 exit test passed; --algae confirmed-eukaryote ceiling $v Mb")
        if ($r.code) { throw "git commit: $($r.out)" }
    }
    $bundle = Join-Path $W 'wp4_review'
    Remove-Item -LiteralPath $bundle -Recurse -Force -ErrorAction SilentlyContinue
    New-Item -ItemType Directory -Force $bundle | Out-Null
    $r = GitRun $MR @('format-patch', 'windows-port..algae/wp4-ceiling', '-o', $bundle)
    if ($r.code) { throw "git format-patch: $($r.out)" }
    Copy-Item -LiteralPath $res -Destination $bundle
    @{ value = $v; head = (GitRun $MR @('rev-parse', '--short', 'HEAD')).out }
}

Add-Step 'wp4-merge' 'solver' 'After the independent review passes: merge algae/wp4-ceiling into windows-port, rebuild' {
    $log = Join-Path $LOGS 'wp4-merge.log'
    $anc = GitRun $MR @('merge-base', '--is-ancestor', 'algae/wp4-ceiling', 'windows-port')
    if ($anc.code -ne 0) {
        if (-not $Wp4ReviewPassed) {
            Gate ("Package 4 passed its tests. Dan's rule: an independent review before merging. Send the folder $W\wp4_review " +
                  "(the patches plus wp4_results.md) to a review session. When it passes, run again with -Wp4ReviewPassed.")
        }
        Assert-CleanTree $MR
        $r = GitRun $MR @('checkout', 'windows-port'); if ($r.code) { throw $r.out }
        $r = GitRun $MR @('merge', '--no-ff', '-m', 'Merge algae/wp4-ceiling: package 4 evidence-gated eukaryote ceiling (reviewed)', 'algae/wp4-ceiling')
        Add-Content -LiteralPath $log -Value $r.out -Encoding UTF8
        if ($r.code) { GitRun $MR @('merge', '--abort') | Out-Null; Gate "Merging algae/wp4-ceiling had conflicts and was undone:`n$($r.out)" }
    }
    $r = GitRun $MR @('checkout', 'windows-port'); if ($r.code) { throw $r.out }
    Build-Crates $log
    @{ windows_port = (GitRun $MR @('rev-parse', '--short', 'windows-port')).out }
}

# ---------------- prep track: tools, marker references, host sketches (can run in a second window now)
Add-Step 'tools' 'prep' 'Install sra-tools, DIAMOND, BLAST+, MAFFT, FastTree into C:\bio (official Windows builds)' {
    $log = Join-Path $LOGS 'tools.log'
    $dl = "$BIO\dl"
    New-Item -ItemType Directory -Force $BIOBIN, $dl | Out-Null
    if (-not (Test-Path "$BIOBIN\prefetch.exe")) {
        Download 'https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-win64.zip' "$dl\sra.zip" $log
        New-Item -ItemType Directory -Force "$dl\sra" | Out-Null
        Must -Exe 'tar' -ArgList @('-xf', "$dl\sra.zip", '-C', "$dl\sra") -Log $log -What 'unpack sra-tools'
        $b = Get-ChildItem "$dl\sra" -Recurse -Filter prefetch.exe | Select-Object -First 1
        Copy-Item "$($b.DirectoryName)\*" $BIOBIN -Recurse -Force
    }
    if (-not (Test-Path "$BIOBIN\diamond.exe")) {
        Download 'https://github.com/bbuchfink/diamond/releases/latest/download/diamond-windows.zip' "$dl\diamond.zip" $log
        New-Item -ItemType Directory -Force "$dl\diamond" | Out-Null
        Must -Exe 'tar' -ArgList @('-xf', "$dl\diamond.zip", '-C', "$dl\diamond") -Log $log -What 'unpack DIAMOND'
        Copy-Item (Get-ChildItem "$dl\diamond" -Recurse -Filter diamond.exe | Select-Object -First 1).FullName $BIOBIN
    }
    if (-not (Test-Path "$BIOBIN\blastn.exe")) {
        $base = 'https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/'
        $name = [regex]::Match((& curl.exe -fsSL $base | Out-String), 'ncbi-blast-[0-9.]+\+-x64-win64\.tar\.gz').Value
        if (-not $name) { throw "could not find the BLAST+ Windows package at $base" }
        Download ($base + $name) "$dl\blast.tar.gz" $log
        New-Item -ItemType Directory -Force "$dl\blast" | Out-Null
        Must -Exe 'tar' -ArgList @('-xzf', "$dl\blast.tar.gz", '-C', "$dl\blast") -Log $log -What 'unpack BLAST+'
        $b = Get-ChildItem "$dl\blast" -Recurse -Filter blastn.exe | Select-Object -First 1
        Copy-Item "$($b.DirectoryName)\*" $BIOBIN -Force
    }
    if (-not (Get-MafftDir)) {
        $page = & curl.exe -sSL https://mafft.cbrc.jp/alignment/software/windows.html | Out-String
        $cands = @([regex]::Matches($page, 'mafft-[0-9.]+-win64[A-Za-z0-9.-]*\.zip') | ForEach-Object { $_.Value }) +
                 @('mafft-7.526-win64-signed.zip', 'mafft-7.525-win64-signed.zip', 'mafft-7.520-win64-signed.zip')
        $ok = $false
        foreach ($z in $cands) {
            if ((Invoke-Native -Exe 'curl.exe' -ArgList @('-fsSL', '-o', "$dl\mafft.zip", "https://mafft.cbrc.jp/alignment/software/$z") -Log $log) -eq 0) { $ok = $true; break }
        }
        if (-not $ok) { throw 'could not download MAFFT for Windows' }
        New-Item -ItemType Directory -Force "$BIO\mafft" | Out-Null
        Must -Exe 'tar' -ArgList @('-xf', "$dl\mafft.zip", '-C', "$BIO\mafft") -Log $log -What 'unpack MAFFT'
    }
    if (-not (Test-Path "$BIOBIN\FastTree.exe")) {
        $ok = $false
        foreach ($u in 'https://morgannprice.github.io/fasttree/FastTree.exe', 'http://www.microbesonline.org/fasttree/FastTree.exe') {
            if ((Invoke-Native -Exe 'curl.exe' -ArgList @('-fsSL', '-o', "$BIOBIN\FastTree.exe", $u) -Log $log) -eq 0) { $ok = $true; break }
        }
        if (-not $ok) { throw 'could not download FastTree.exe' }
    }
    # C:\bio\bin and MAFFT on the user PATH, so pilot_runner and algae_markers find them in any window
    $userPath = [Environment]::GetEnvironmentVariable('Path', 'User')
    foreach ($d in $BIOBIN, (Get-MafftDir)) {
        if ($d -and ($userPath -split ';') -notcontains $d) { $userPath = ($userPath.TrimEnd(';') + ";$d").TrimStart(';') }
    }
    [Environment]::SetEnvironmentVariable('Path', $userPath, 'User')
    Set-AlgaeEnv (Join-Path $AL 'marker_placement\src')
    Must -Exe $PY -ArgList @('-m', 'algae_markers', '--tool-dir', $BIOBIN, 'check') -Log $log -What 'algae_markers check'
    & "$BIOBIN\prefetch.exe" --version | Out-String | ForEach-Object { Say "  $($_.Trim())" }
}

Add-Step 'pr2-refs' 'prep' 'Download PR2 5.1.0 and build the 18S and plastid 16S references (a few minutes)' {
    $log = Join-Path $LOGS 'pr2-refs.log'
    $pr2 = Join-Path $DB 'pr2\pr2_version_5.1.0_SSU_taxo_long.fasta.gz'
    Download 'https://github.com/pr2database/pr2database/releases/download/v5.1.0.0/pr2_version_5.1.0_SSU_taxo_long.fasta.gz' $pr2 $log
    Set-AlgaeEnv (Join-Path $AL 'marker_placement\src')
    With-LowPriority {
        Must -Exe $PY -ArgList @('-m', 'algae_markers', '--tool-dir', $BIOBIN, 'build-ref', '--pr2', $pr2, '--out', $REFS, '--threads', "$PrepThreads") -Log $log -What 'algae_markers build-ref'
    }
}

Add-Step 'rbcl-build' 'prep' 'Build the rbcL reference from NCBI GenBank (network-bound; watch the first run)' {
    $log = Join-Path $LOGS 'rbcl-build.log'
    if (Test-Path -LiteralPath (Join-Path $REFS 'rbcL\meta.json')) { Say '  rbcL reference already built'; return }
    if (-not $NcbiEmail) { Gate 'NCBI asks for a contact e-mail: run again with -NcbiEmail you@example.org (or set NCBI_EMAIL). -NcbiApiKey makes it about 3x faster.' }
    Set-AlgaeEnv (Join-Path $AL 'marker_placement\src')
    $a = @('-m', 'algae_markers', '--tool-dir', $BIOBIN, 'build-rbcl-ncbi', '--email', $NcbiEmail, '--out', $REFS, '--threads', "$PrepThreads")
    if ($NcbiApiKey) { $a += @('--api-key', $NcbiApiKey) }
    With-LowPriority { Must -Exe $PY -ArgList $a -Log $log -What 'algae_markers build-rbcl-ncbi' }
}

Add-Step 'rbcl-calibrate' 'prep' 'Calibrate rbcL novelty cut-offs (leave-one-taxon-out; a few hours at low priority)' {
    $log = Join-Path $LOGS 'rbcl-calibrate.log'
    Set-AlgaeEnv (Join-Path $AL 'marker_placement\src')
    $a = @('-m', 'algae_markers', '--tool-dir', $BIOBIN, 'calibrate', '--refs', $REFS, '--marker', 'rbcL', '--out', $CALIB, '--threads', "$PrepThreads")
    if (Test-Path -LiteralPath (Join-Path $CALIB 'trials_rbcL.tsv')) { $a += '--reuse-trials' }
    With-LowPriority { Must -Exe $PY -ArgList $a -Log $log -What 'algae_markers calibrate --marker rbcL' }
}

Add-Step 'rbcl-apply' 'prep' 'Rebuild the rbcL reference with the calibrated cut-offs (from the downloaded records, no new download)' {
    $log = Join-Path $LOGS 'rbcl-apply.log'
    Set-AlgaeEnv (Join-Path $AL 'marker_placement\src')
    $raw = Join-Path $REFS 'rbcL_ncbi_lineages.fasta'
    $th = Join-Path $CALIB 'thresholds.json'
    foreach ($f in $raw, $th) { if (-not (Test-Path -LiteralPath $f)) { throw "missing $f" } }
    With-LowPriority {
        Must -Exe $PY -ArgList @('-m', 'algae_markers', '--tool-dir', $BIOBIN, 'build-ref-fasta', '--marker', 'rbcL', '--fasta', $raw,
            '--out', $REFS, '--thresholds', $th, '--min-length', '500', '--threads', "$PrepThreads") -Log $log -What 'rebuild rbcL with calibrated cut-offs'
    }
    Say "  rbcL cut-offs: $th. Send the folder $CALIB back to the project so the calibration can go into marker_placement\calibration." 'Green'
}

Add-Step 'host-sketches' 'prep' 'Sketch the host genomes for the host-DNA filter (human always; the rest from the host list)' {
    $log = Join-Path $LOGS 'host-sketches.log'
    New-Item -ItemType Directory -Force $HOSTDIR | Out-Null
    $hostScript = Join-Path $AL 'host_filter\hosts\build_hosts.ps1'
    Set-AlgaeEnv (Join-Path $AL 'host_filter\src')
    if (Test-Path -LiteralPath $hostScript) {
        # The full host list (thread "Prepare host genomes for the filter") downloads and sketches every host itself.
        With-LowPriority {
            Must -Exe 'powershell' -ArgList @('-ExecutionPolicy', 'Bypass', '-File', $hostScript, '-Data', $Data, '-Threads', "$PrepThreads", '-Python', $PY) -Log $log -What 'host list download and sketch'
        }
    } else {
        Say '  the host list script is not in the repo yet; sketching human only' 'Yellow'
    }
    $human = Join-Path $HOSTDIR 'human.hsk'
    if (-not (Test-Path -LiteralPath $human)) {
        $fa = Join-Path $HOSTDIR 'genomes\GCF_000001405.40_GRCh38.p14_genomic.fna.gz'
        Download 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz' $fa $log
        With-LowPriority {
            Must -Exe $PY -ArgList @('-m', 'host_filter', 'build', '--fasta', $fa, '--name', 'human', '--out', $human, '--threads', "$PrepThreads") -Log $log -What 'host_filter build human'
        }
    }
    Must -Exe $PY -ArgList @('-m', 'host_filter', 'info', $human) -Log $log -What 'host_filter info'
}

# ---------------- pilot track: config, smoke checks, batch 4a, controls, forecast
Add-Step 'pilot-config' 'pilot' 'Write pilot_runner\pilot.toml from pilot.pc.toml; check every database it names exists' {
    $log = Join-Path $LOGS 'pilot-config.log'
    $need = @('wp4-merge', 'tools', 'pr2-refs', 'rbcl-apply', 'host-sketches') | Where-Object { -not (Test-Done $_) }
    if ($need) { Gate "The pilot needs these steps first: $($need -join ', '). Run them (for example -Track prep, -Track solver), then this again." }
    if (-not (Test-Path -LiteralPath $PILOT_TOML)) {
        Copy-Item -LiteralPath (Join-Path $PSScriptRoot 'pilot.pc.toml') -Destination $PILOT_TOML
        Say "  wrote $PILOT_TOML"
    }
    New-Item -ItemType Directory -Force 'C:\AlgaePilot\scratch', 'C:\AlgaePilot\solver_scratch', (Join-Path $Data 'pilot') | Out-Null
    $probe = @'
import sys, tomllib, os
c = tomllib.load(open(sys.argv[1], "rb"))
miss = []
q = c.get("qc", {})
for k in ("diamond_db", "taxdump"):
    if not q.get(k) or not os.path.exists(q[k]):
        miss.append(f"[qc] {k} = {q.get(k)!r} does not exist (thread: Build the quality-check protein database)")
if not c.get("commands", {}).get("markers"):
    miss.append("[commands] markers is not set: every bin would be 'unscored' (thread: Hook up the completeness scanner)")
for n, p in c.get("host", {}).get("sketches", {}).items():
    if not os.path.exists(p):
        miss.append(f"[host.sketches] {n} = {p} does not exist")
if not os.path.exists(c.get("place", {}).get("refs", "")):
    miss.append("[place] refs does not exist")
print("\n".join(miss) if miss else "OK")
'@
    $res = (& $PY -c $probe $PILOT_TOML | Out-String).Trim()
    Add-Content -LiteralPath $log -Value $res -Encoding UTF8
    if ($res -ne 'OK') { Gate "pilot.toml ($PILOT_TOML) is not ready:`n$res`nFill these in from the threads named, then run again." }
    $v = Get-DoneInfo 'wp4-evaluate'
    Say "  pilot.toml ready; --algae ceiling for confirmed eukaryotes: $(if ($v) { $v.value } else { '?' }) Mb"
}

Add-Step 'smoke' 'pilot' 'Smoke checks from CONTROLS.md section 1: tests, dry run, bm-graph flags, check, plan' {
    $log = Join-Path $LOGS 'smoke.log'
    $src = Join-Path $AL 'pilot_runner\src'
    Ensure-Pytest $log
    if (-not (Test-Done 'smoke__pytest')) {
        $env:PYTHONPATH = $src
        Must -Exe $PY -ArgList @('-m', 'pytest', '-q', '-p', 'no:cacheprovider') -Log $log -Cwd (Join-Path $AL 'pilot_runner') -What 'pilot_runner tests'
        Set-Done 'smoke__pytest'
    }
    if (-not (Test-Done 'smoke__dryrun')) {
        Set-AlgaeEnv ''
        Remove-Item Env:PYTHONPATH -ErrorAction SilentlyContinue
        Must -Exe $PY -ArgList @((Join-Path $AL 'pilot_runner\dryrun\dryrun.py'), "$(Split-Path -Parent $Root)\Algae_ID dryrun", '--bio-bin', $BIOBIN) -Log $log -What 'pilot dry run'
        Set-Done 'smoke__dryrun'
    }
    $bmg = Join-Path $MR 'crates\bm-graph\target\release\bm-graph.exe'
    $help = (& $bmg --help 2>&1 | Out-String)
    Add-Content -LiteralPath $log -Value $help -Encoding UTF8
    $missing = @('--max-bases', '--max-ram-gb', '--threads', '--pairs', '--out') | Where-Object { $help -notmatch [regex]::Escape($_) }
    if ($missing) { Gate "bm-graph --help does not list $($missing -join ', '). Fix [commands] assemble in pilot.toml to the real flag names (see $log), then run again." }
    $env:PYTHONPATH = $src; $env:PATH = "$BIOBIN$SEP$(Get-MafftDir)$SEP$env:PATH"
    Must -Exe $PY -ArgList @('-m', 'pilot_runner', 'check', '--config', $PILOT_TOML) -Log $log -What 'pilot_runner check'
    Must -Exe $PY -ArgList @('-m', 'pilot_runner', 'plan', '--config', $PILOT_TOML, '--slice', 'E') -Log $log -What 'pilot_runner plan'
    $plan = Get-Content -LiteralPath $log -Raw
    $acc = 'SRR37784535', 'ERR13834996', 'SRR7526649', 'ERR10493237' | Where-Object { $plan -notmatch $_ }
    if ($acc) { Gate "plan --slice E does not list $($acc -join ', '); check the shortlist path in pilot.toml." }
}

Add-Step 'batch-4a' 'pilot' 'Batch 4a: the positive controls (slice E), about 10.5 h. Close other programs; pause Windows Update' {
    $log = Join-Path $LOGS 'batch-4a.log'
    $env:PYTHONPATH = Join-Path $AL 'pilot_runner\src'; $env:PATH = "$BIOBIN$SEP$(Get-MafftDir)$SEP$env:PATH"
    $c = Invoke-Native -Exe $PY -ArgList @('-m', 'pilot_runner', 'run', '--config', $PILOT_TOML, '--slice', 'E') -Log $log
    if ($c -eq 4) { Gate "The runner stopped: three controls in a row failed at the same step, which means a setup problem. Read $(Join-Path $Data 'pilot\pilot_summary.tsv') and the step logs, fix pilot.toml, then run: python -m pilot_runner run --config pilot.toml --slice E --retry-failed (or run this again)." }
    if ($c -ne 0) { throw "pilot_runner run exited with $c; run again to resume" }
}

Add-Step 'controls' 'pilot' 'Pass or fail for the controls (pilot_runner controls)' {
    $log = Join-Path $LOGS 'controls.log'
    $env:PYTHONPATH = Join-Path $AL 'pilot_runner\src'
    $c = Invoke-Native -Exe $PY -ArgList @('-m', 'pilot_runner', 'controls', '--config', $PILOT_TOML) -Log $log
    switch ($c) {
        0 { Say '  controls PASS (read each warning; CONTROLS.md section 5)' 'Green' }
        1 { Gate "A control FAILED. See $log and $(Join-Path $Data 'pilot\report\pilot_report.html'); CONTROLS.md section 4 says what to do per check. After a fix: python -m pilot_runner reset --config pilot.toml <run> --from <step>, then run -From batch-4a." }
        3 { throw 'no control has finished yet; run -From batch-4a' }
        5 { throw 'no control was selected; check include_slices in pilot.toml' }
        default { throw "pilot_runner controls exited with $c" }
    }
}

Add-Step 'estimate' 'pilot' 'Update the time and RAM forecast from the measured control runs (estimate.py --summary)' {
    $log = Join-Path $LOGS 'estimate.log'
    $out = Join-Path $W 'pilot_estimate_measured.csv'
    Must -Exe $PY -ArgList @((Join-Path $AL 'research\pilot-estimate\estimate.py'), '--summary', (Join-Path $Data 'pilot\pilot_summary.tsv'), '--out', $out) -Log $log -What 'estimate.py --summary'
    Say ("Batch 4a is done and the forecast is updated: $out (summary in $log). " +
         "Go or no-go is Dan's (CONTROLS.md section 5). This script does not start the full run: python -m pilot_runner run --config pilot.toml") 'Green'
}

# ================================================================ main
$sel = $Steps | Where-Object { $_.Track -eq 'common' -or $Track -eq 'all' -or $_.Track -eq $Track }

if ($From) {
    $f = $Steps | Where-Object { $_.Name -eq $From }
    if (-not $f) { throw "no step named $From (run -List)" }
    $after = $false
    foreach ($s in $Steps) {
        if ($s.Name -eq $From) { $after = $true }
        if ($after -and $s.Track -eq $f.Track) {
            Get-ChildItem -LiteralPath $DONE -Filter "$($s.Name)*.json" | Where-Object { $_.BaseName -eq $s.Name -or $_.BaseName -like "$($s.Name)__*" } | Remove-Item -Force
        }
    }
    Say "forgot $From and the later $($f.Track) steps"
}

if ($List) {
    foreach ($s in $Steps) {
        $st = if ($s.Always) { 'every run' } elseif (Test-Done $s.Name) { 'done' } else { 'to do' }
        '{0,-15} {1,-7} {2,-10} {3}' -f $s.Name, $s.Track, $st, $s.Desc
    }
    exit 0
}

Start-Transcript -LiteralPath (Join-Path $LOGS "session_$(Get-Date -Format 'yyyyMMdd_HHmmss').txt") | Out-Null
$exit = 0
try {
    foreach ($s in $sel) {
        if ($Step -and $s.Name -ne $Step -and $s.Track -ne 'common') { continue }
        if (-not $s.Always -and (Test-Done $s.Name)) { Say "$($s.Name): done" 'DarkGray'; continue }
        Say "$($s.Name): $($s.Desc)" 'White'
        $lock = Use-Lock $s.Name
        try {
            $t0 = Get-Date
            $info = & $s.Run
            if (-not $s.Always) {
                $h = @{}; if ($info -is [hashtable]) { $h = $info }
                $h.minutes = [math]::Round(((Get-Date) - $t0).TotalMinutes, 1)
                Set-Done $s.Name $h
            }
            Say "$($s.Name): finished" 'Green'
        } finally { $lock.Dispose() }
    }
    Remove-Item -LiteralPath (Join-Path $W 'NEXT.txt') -ErrorAction SilentlyContinue
    Say 'all selected steps are done' 'Green'
} catch [GateStop] {
    Say "CHECKPOINT: $($_.Exception.Message)" 'Yellow'
    Say "(also in $W\NEXT.txt; run the same command again when done)" 'Yellow'
    $exit = 2
} catch {
    Say "FAILED: $($_.Exception.Message)" 'Red'
    Say "Logs: $LOGS. Run the same command again to retry from this step." 'Red'
    $exit = 1
} finally {
    try { [void][RB.Power]::SetThreadExecutionState([uint32]2147483648) } catch { }
    Stop-Transcript | Out-Null
}
exit $exit
