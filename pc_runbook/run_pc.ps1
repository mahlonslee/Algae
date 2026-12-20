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
  powershell -ExecutionPolicy Bypass -File .\run_pc.ps1 -From wp4-evaluate    # redo from a step
  powershell -ExecutionPolicy Bypass -File .\run_pc.ps1 -Redo wp4_pos150__T4  # redo one test run
#>
[CmdletBinding()]
param(
    [ValidateSet('all', 'solver', 'prep', 'pilot')][string]$Track = 'all',
    [string]$Step,                     # run only this step
    [string]$From,                     # forget this step and every later one of the same track, then run
    [switch]$List,                     # show the steps and which are done, then stop
    [string[]]$Redo,                   # redo single package 4 test runs, e.g. -Redo wp4_pos150__T4 (label__tier)
    [switch]$MergeFixApproved,         # package 3 review items A to D passed: merge algae/wp3-merge
    [switch]$Wp4ReviewPassed,          # the independent review of package 4 passed: merge algae/wp4-ceiling
    [switch]$PilotWithoutWp4,          # Dan's call only: run the pilot on windows-port without package 4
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
    $shown = @(); $hide = $false
    foreach ($x in $ArgList) { if ($hide) { $shown += '***' } else { $shown += $x }; $hide = ($x -eq '--email' -or $x -eq '--api-key') }
    Add-Content -LiteralPath $Log -Value "`r`n>>> $(Get-Date -Format s) [$Cwd] $Exe $($shown -join ' ')" -Encoding UTF8
    if ($Cwd) { Push-Location -LiteralPath $Cwd }
    $old = $ErrorActionPreference; $ErrorActionPreference = 'Continue'
    try {
        & $Exe @ArgList 2>&1 | ForEach-Object {
            # Windows PowerShell 5.1 wraps each stderr line in an ErrorRecord; show its text, not the type name
            if ($_ -is [System.Management.Automation.ErrorRecord]) { $s = $_.Exception.Message } else { $s = "$_" }
            if ($s -and $s -ne 'System.Management.Automation.RemoteException') {
                Write-Host $s; Add-Content -LiteralPath $Log -Value $s -Encoding UTF8
            }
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
    try {
        $out = & git.exe -C $repo @a 2>&1 | ForEach-Object {
            if ($_ -is [System.Management.Automation.ErrorRecord]) { $_.Exception.Message } else { "$_" }
        }
        $code = $LASTEXITCODE
    }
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

function Use-Branch([string]$b) {
    # Never move HEAD over someone else's uncommitted work.
    if ((Current-Branch) -eq $b) { return }
    Assert-CleanTree $MR
    $r = GitRun $MR @('checkout', $b)
    if ($r.code) { throw "git checkout ${b}: $($r.out)" }
}

function Test-Wp4Applied {
    # Is the package 4 patch anywhere on algae/wp4-ceiling (not only at its tip)?
    $r = GitRun $MR @('log', '--format=%s', 'algae/wp4-ceiling')
    return ($r.code -eq 0 -and ($r.out -split "`n" | Where-Object { $_ -like "$WP4_SUBJECT*" }))
}

function Test-Wp3Merged { (GitRun $MR @('merge-base', '--is-ancestor', 'algae/wp3-merge', 'windows-port')).code -eq 0 }

function Run-Tier {
    # One solver test run through tools\algae\run_tiers.py, remembered as its own sub-step.
    param([string]$StepName, [string]$Label, [string]$Tier, [string[]]$Extra = @())
    $key = "${StepName}__${Label}__${Tier}"
    if (Test-Done $key) { Say "  $Label ${Tier}: done before" 'DarkGray'; return }
    $asmDir = Join-Path $Root "work\tiers\$Tier\asm"
    $asmLog = Join-Path $Root "work\tiers\$Tier\asm.log"
    $started = "asm_started__$Tier"
    $args2 = @((Join-Path $MR 'tools\algae\run_tiers.py'), '--label', $Label, '--tiers', $Tier, '--threads', "$Threads")
    $finished = (Test-Path -LiteralPath $asmLog) -and (Select-String -LiteralPath $asmLog -Pattern 'max footprint' -Quiet)
    if (-not (Test-Path -LiteralPath (Join-Path $asmDir 'unitig_graph.gfa'))) {
        Set-Done $started            # an assembly is about to start
    } elseif ((Test-Done $started) -and -not $finished) {
        # this driver started an assembly here and bm-graph never wrote its closing line: it was cut off
        Say "  ${Tier}: the last assembly was cut off; assembling again" 'Yellow'
        $args2 += '--fresh-assembly'
    }
    if ($Extra.Count) { $args2 += '--'; $args2 += $Extra }
    Say "  $Label $Tier $($Extra -join ' ')"
    Set-SolverEnv
    $log = Join-Path $LOGS "$StepName.log"
    Must -Exe $PY -ArgList $args2 -Log $log -Cwd $MR -What "run_tiers $Label $Tier"
    Set-Done $key @{ label = $Label; tier = $Tier; extra = ($Extra -join ' ') }
}

function Ensure-Pytest([string]$log) {
    $c = Invoke-Native -Exe $PY -ArgList @('-m', 'pytest', '--version') -Log $log
    if ($c -ne 0) { Must -Exe $PY -ArgList @('-m', 'pip', 'install', 'pytest') -Log $log -What 'pip install pytest' }
}

function Download([string]$url, [string]$dest, [string]$log) {
    if (Test-Path -LiteralPath $dest) { return }
    New-Item -ItemType Directory -Force (Split-Path -Parent $dest) | Out-Null
    Say "  downloading $url"
    Must -Exe 'curl.exe' -ArgList @('-fL', '--no-progress-meter', '--retry', '5', '-C', '-', '-o', "$dest.part", $url) -Log $log -What "download $url"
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
        Use-Branch 'windows-port'
        Assert-CleanTree $MR
        $r = GitRun $MR @('merge', '--no-ff', '-m', 'Merge algae/wp3-merge: package 3 eukaryote markers (review items A to D closed)', 'algae/wp3-merge')
        Add-Content -LiteralPath $log -Value $r.out -Encoding UTF8
        if ($r.code) {
            GitRun $MR @('merge', '--abort') | Out-Null
            Gate "The merge of algae/wp3-merge into windows-port had conflicts and was undone:`n$($r.out)`nResolve it by hand (or ask the package 3 thread), then run again."
        }
    }
    Use-Branch 'windows-port'
    Build-Crates $log
    $run = Get-Content -LiteralPath (Join-Path $MR 'python\opus_onephase\run.py') -Raw
    if ($run -notmatch 'euk_markers\s*=\s*True') {
        Say '  note: run.py does not seem to turn euk_markers on in --algae; every run here sets it explicitly anyway' 'Yellow'
    }
    @{ windows_port = (GitRun $MR @('rev-parse', '--short', 'windows-port')).out }
}

Add-Step 'wp4-branch' 'solver' 'Branch algae/wp4-ceiling; add test tiers T4d, T5e, T9; extract A. thaliana chromosome 1' {
    $log = Join-Path $LOGS 'wp4-branch.log'
    if (-not (Test-Wp3Merged)) { throw 'package 3 (algae/wp3-merge) is not in windows-port yet: run step merge-fix first' }
    $have = GitRun $MR @('rev-parse', '--verify', '--quiet', 'refs/heads/algae/wp4-ceiling')
    if ($have.code -eq 0) { Use-Branch 'algae/wp4-ceiling' }     # a tiers.json left modified by a cut-off run here is fine
    else {
        Assert-CleanTree $MR
        $r = GitRun $MR @('checkout', '-b', 'algae/wp4-ceiling', 'windows-port'); if ($r.code) { throw "git checkout -b: $($r.out)" }
    }
    $chr1 = Join-Path $Data 'sim\athaliana_chr1.fna.gz'
    if (-not (Test-Path -LiteralPath $chr1)) {
        $src = Join-Path $Data 'refs\athaliana\GCF_000001735.4_TAIR10.1_genomic.fna.gz'
        Must -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'helpers\extract_first_seq.py'), $src, $chr1) -Log $log -What 'extract A. thaliana chromosome 1'
    }
    $tj = Join-Path $MR 'tools\algae\tiers.json'
    Must -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'helpers\merge_tiers.py'), $tj, (Join-Path $PSScriptRoot 'wp4_tiers.json')) -Log $log -What 'add the package 4 tiers'
    $st = GitRun $MR @('status', '--porcelain', 'tools/algae/tiers.json')
    if ($st.out) {
        $r = GitRun $MR @('commit', '-m', 'Add package 4 test tiers T4d (depth stress), T5e (equal-depth host) and T9 (marker-poor soup)', '--', 'tools/algae/tiers.json')
        if ($r.code) { throw "git commit: $($r.out)" }
    }
    @{ head = (GitRun $MR @('rev-parse', '--short', 'HEAD')).out }
}

Add-Step 'wp4-baseline' 'solver' 'Package 3 baseline runs before the patch (about half a day; new tiers assemble here)' {
    $log = Join-Path $LOGS 'wp4-baseline.log'
    Use-Branch 'algae/wp4-ceiling'
    if (Test-Wp4Applied) { throw 'the package 4 patch is already on algae/wp4-ceiling; the baseline must run before it. To redo the baseline, reset the branch to its tier commit first.' }
    Build-Crates $log
    Set-SolverEnv
    Ensure-Pytest $log
    Must -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'unit_tests.py'), '--python-dir', (Join-Path $MR 'python'), '--out', (Join-Path $W 'wp4_unit_base.txt')) -Log $log -What 'unit tests (baseline)'
    foreach ($t in 'T6', 'T6s') { Run-Tier 'wp4-baseline' 'wp4_base_off' $t }
    foreach ($t in 'T1', 'T2', 'T3a', 'T3b', 'T3s', 'T5') { Run-Tier 'wp4-baseline' 'wp4_base_algae45' $t ($ALG + @('--set', 'max_genome_bp_euk=45e6')) }
    foreach ($t in 'T1', 'T2', 'T3a', 'T3b', 'T3s', 'T4', 'T5', 'T5e', 'T9', 'T7') { Run-Tier 'wp4-baseline' 'wp4_base_algae' $t $ALG }
}

Add-Step 'wp4-apply' 'solver' 'Apply pc_runbook\patches\wp4_ceiling.patch (= research/package4) with git am -3, rebuild (ABI 9), cargo test' {
    $log = Join-Path $LOGS 'wp4-apply.log'
    Use-Branch 'algae/wp4-ceiling'
    if (-not (Test-Wp4Applied)) {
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
    Use-Branch 'algae/wp4-ceiling'
    if (-not (Test-Wp4Applied)) { throw 'the package 4 patch is not on algae/wp4-ceiling: run step wp4-apply' }
    Set-SolverEnv
    Ensure-Pytest $log
    if (-not (Test-Done 'wp4-tests__unit')) {
        Must -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'unit_tests.py'), '--python-dir', (Join-Path $MR 'python'), '--out', (Join-Path $W 'wp4_unit_new.txt')) -Log $log -What 'unit tests (package 4)'
        Set-Done 'wp4-tests__unit'
    }
    # S: nothing changes by accident
    foreach ($t in 'T6', 'T6s') { Run-Tier 'wp4-tests' 'wp4_S1_off' $t }
    foreach ($t in 'T1', 'T2', 'T3a', 'T3b', 'T3s', 'T5') { Run-Tier 'wp4-tests' 'wp4_S2' $t ($ALG + @('--set', 'max_genome_bp_euk_pos=45e6')) }
    # The plan runs the switch-off checks first: stop before two days of runs if the patch changed anything by accident
    $c = Invoke-Native -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'wp4_check.py'), '--repo', $MR, '--only', 'S',
        '--unit-base', (Join-Path $W 'wp4_unit_base.txt'), '--unit-new', (Join-Path $W 'wp4_unit_new.txt'), '--out', (Join-Path $W 'wp4_S.md')) -Log $log
    if ($c -eq 1) { Gate "A switch-off check (S1, S2 or S4) FAILED: package 4 changed results it must not change. See $W\wp4_S.md and post it to the package 4 thread. Do not merge." }
    if ($c -ne 0) { throw "wp4_check.py --only S exited with $c; see $log" }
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
    if ($c -eq 2) { throw "some package 4 runs are missing or were run from a dirty tree; see $out. Redo them with -Redo <label>__<tier>." }
    if ($c -ne 0 -and $c -ne 1) { throw "wp4_check.py failed (exit code $c); see $log" }
    $ch = Read-Choice
    if ($c -eq 1) {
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
    if ($c -eq 2 -or $c -eq 3) { throw "wp4_check.py --h1 could not evaluate (exit code $c); see $log" }
    if ($c -ne 0) { Gate "H1 failed at $v Mb (T7 moved more than 0.5 points). See $W\wp4_h1.md. Do not merge package 4; post it to the package 4 thread." }
}

Add-Step 'wp4-finish' 'solver' 'Write the chosen value into --algae, commit the results, export the review bundle' {
    $log = Join-Path $LOGS 'wp4-finish.log'
    Use-Branch 'algae/wp4-ceiling'
    $v = (Read-Choice).value
    $runpy = Join-Path $MR 'python\opus_onephase\run.py'
    $txt = [System.IO.File]::ReadAllText($runpy)
    # write the chosen value whatever is there now (a -Redo can turn an earlier 200 into 150)
    $pat = 'P\.max_genome_bp_euk, P\.max_genome_bp_euk_pos = 45e6, (150|200)e6'
    $n = ([regex]::Matches($txt, $pat)).Count
    if ($n -ne 1) { throw "expected one '--algae' ceiling line in run.py, found $n" }
    $new = [regex]::Replace($txt, $pat, "P.max_genome_bp_euk, P.max_genome_bp_euk_pos = 45e6, ${v}e6")
    if ($new -ne $txt) { [System.IO.File]::WriteAllText($runpy, $new) }
    $paths = @('results/wp4_results.md', 'python/opus_onephase/run.py')   # also after a stop between the edit and the commit
    $res = Join-Path $MR 'results\wp4_results.md'
    Copy-Item -LiteralPath (Join-Path $W 'wp4_results.md') -Destination $res -Force
    Add-Content -LiteralPath $res -Value ("`n" + (Get-Content -LiteralPath (Join-Path $W 'wp4_h1.md') -Raw)) -Encoding UTF8
    $r = GitRun $MR (@('add', '-f', '--') + $paths); if ($r.code) { throw "git add: $($r.out)" }
    $st = GitRun $MR (@('diff', '--cached', '--name-only', '--') + $paths)
    if ($st.out) {
        # commit only these paths, whatever else may be staged
        $r = GitRun $MR (@('commit', '-m', "Package 4 exit test passed; --algae confirmed-eukaryote ceiling $v Mb", '--') + $paths)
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
        Use-Branch 'windows-port'
        Assert-CleanTree $MR
        $r = GitRun $MR @('merge', '--no-ff', '-m', 'Merge algae/wp4-ceiling: package 4 evidence-gated eukaryote ceiling (reviewed)', 'algae/wp4-ceiling')
        Add-Content -LiteralPath $log -Value $r.out -Encoding UTF8
        if ($r.code) { GitRun $MR @('merge', '--abort') | Out-Null; Gate "Merging algae/wp4-ceiling had conflicts and was undone:`n$($r.out)" }
    }
    Use-Branch 'windows-port'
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
    # Read and write the raw registry value so %VAR% entries in it stay unexpanded.
    $key = Get-Item 'HKCU:\Environment'
    $userPath = [string]$key.GetValue('Path', '', 'DoNotExpandEnvironmentNames')
    $newPath = $userPath
    foreach ($d in $BIOBIN, (Get-MafftDir)) {
        if ($d -and ($newPath -split ';') -notcontains $d) { $newPath = ($newPath.TrimEnd(';') + ";$d").TrimStart(';') }
    }
    if ($newPath -ne $userPath) {
        New-ItemProperty -Path 'HKCU:\Environment' -Name Path -Value $newPath -PropertyType ExpandString -Force | Out-Null
        [Environment]::SetEnvironmentVariable('ALGAE_RUNBOOK_PATH_REFRESH', '1', 'User')     # tells open programs that the user environment changed
        [Environment]::SetEnvironmentVariable('ALGAE_RUNBOOK_PATH_REFRESH', $null, 'User')
        Say "  added C:\bio\bin and MAFFT to your user PATH (new windows see it)"
    }
    Set-AlgaeEnv (Join-Path $AL 'marker_placement\src')
    Must -Exe $PY -ArgList @('-m', 'algae_markers', '--tool-dir', $BIOBIN, 'check') -Log $log -What 'algae_markers check'
    & "$BIOBIN\prefetch.exe" --version | Out-String | ForEach-Object { Say "  $($_.Trim())" }
}

Add-Step 'pydeps' 'prep' 'Install pytest and pyhmmer into the solver .venv (pyhmmer confirms the completeness scanner hits)' {
    $log = Join-Path $LOGS 'pydeps.log'
    Ensure-Pytest $log
    $c = Invoke-Native -Exe $PY -ArgList @('-c', 'import pyhmmer') -Log $log
    if ($c -ne 0) { Must -Exe $PY -ArgList @('-m', 'pip', 'install', 'pyhmmer') -Log $log -What 'pip install pyhmmer' }
}

Add-Step 'qc-db' 'prep' 'Build the QC protein database: DIAMOND .dmnd, taxdump, organelle list (euk_qc\scripts\build_qc_db.ps1; a few hours, mostly download)' {
    $log = Join-Path $LOGS 'qc-db.log'
    $script = Join-Path $AL 'euk_qc\scripts\build_qc_db.ps1'
    if (-not (Test-Path -LiteralPath $script)) {
        Say '  euk_qc\scripts\build_qc_db.ps1 is not in this repo yet (PR 19); skipped for now, the next run picks it up' 'Yellow'
        return 'SKIP'
    }
    $ps = (Get-Process -Id $PID).Path
    $common = @('-NoProfile', '-ExecutionPolicy', 'Bypass', '-File', $script, '-DbDir', $DB, '-Diamond', "$BIOBIN\diamond.exe", '-Python', $PY)
    Must -Exe $ps -ArgList ($common + @('-PlanOnly')) -Log $log -Cwd $AL -What 'build_qc_db.ps1 -PlanOnly'
    With-LowPriority {
        $c = Invoke-Native -Exe $ps -ArgList ($common + @('-Threads', "$PrepThreads")) -Log $log -Cwd $AL
        if ($c -eq 3) { throw "some RefSeq downloads failed after retries (build_qc_db.ps1 exit 3); run again to resume. See $log" }
        if ($c -ne 0) { throw "build_qc_db.ps1 failed (exit code ${c}; 1 self-test failed, 2 DIAMOND or Python not found, 4 diamond makedb failed); see $log" }
    }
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

Add-Step 'pilot-toml' 'prep' 'Write pilot_runner\pilot.toml from pc_runbook\pilot.pc.toml (only if it does not exist)' {
    if (Test-Path -LiteralPath $PILOT_TOML) { Say "  $PILOT_TOML already exists; left as it is" ; return }
    Copy-Item -LiteralPath (Join-Path $PSScriptRoot 'pilot.pc.toml') -Destination $PILOT_TOML
    Say "  wrote $PILOT_TOML"
}

Add-Step 'busco-rhodophyta' 'prep' 'Download the red algae BUSCO set rhodophyta_odb12.2 once (93 MB, busco-data.ezlab.org) and add it to [commands] markers in pilot.toml' {
    # Without it a red alga is graded on the green or diatom set: batch 1's whole Cyanidioschyzon
    # genome read LQ (48.6%). BUSCO asks users to download its sets once and keep them; this does.
    $log = Join-Path $LOGS 'busco-rhodophyta.log'
    $name = 'rhodophyta_odb12.2'
    $file = "$name.2026-05-13.tar.gz"        # the date and md5 are from busco-data.ezlab.org/v5/data/file_versions.tsv
    $md5 = 'a93fc6958d6fac1c590b21793fafc9cd'
    $dir = Join-Path $Data 'busco\x_rhodophyta'
    $set = Join-Path $dir $name
    if (-not (Test-Path -LiteralPath (Join-Path $set 'scores_cutoff'))) {
        $tgz = Join-Path $dir $file
        Download "https://busco-data.ezlab.org/v5/data/lineages/$file" $tgz $log
        $got = (Get-FileHash -LiteralPath $tgz -Algorithm MD5).Hash.ToLower()
        if ($got -ne $md5) {
            Remove-Item -LiteralPath $tgz -Force
            throw "$file has MD5 $got, not $md5 (a broken download, or BUSCO replaced the file); run this step again"
        }
        Must -Exe 'tar.exe' -ArgList @('-xzf', $tgz, '-C', $dir) -Log $log -What "unpack $file"
        Remove-Item -LiteralPath $tgz -Force
    }
    $n = @(Get-ChildItem -LiteralPath (Join-Path $set 'hmms') -Filter '*.hmm').Count
    if ($n -ne 1556) { throw "$set holds $n HMM profiles, not 1556: delete the folder and run this step again" }
    Say "  $name in $set ($n profiles)"
    if (Test-Path -LiteralPath $PILOT_TOML) {
        Must -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'helpers\add_marker_set.py'), $PILOT_TOML, $set) -Log $log -What 'add the red algae set to [commands] markers in pilot.toml'
    }
    Say '  Re-score finished jobs that hold red algae with: python -m pilot_runner reset --config pilot.toml <job> --from qc, then run (no download)' 'Green'
}

Add-Step 'host-sketches' 'prep' 'Download and sketch the host genomes and write the [host] tables into pilot.toml (host_filter\hosts\prepare_hosts.py)' {
    $log = Join-Path $LOGS 'host-sketches.log'
    $script = Join-Path $AL 'host_filter\hosts\prepare_hosts.py'
    if (-not (Test-Path -LiteralPath $script)) {
        Say '  host_filter\hosts\prepare_hosts.py is not in this repo yet (PR 15); skipped for now, the next run picks it up' 'Yellow'
        return 'SKIP'
    }
    if (-not (Test-Path -LiteralPath $PILOT_TOML)) { throw "no ${PILOT_TOML}: run step pilot-toml first" }
    New-Item -ItemType Directory -Force $HOSTDIR | Out-Null
    $env:PYTHONPATH = Join-Path $AL 'host_filter\src'; $env:PYTHONIOENCODING = 'utf-8'
    With-LowPriority {
        $c = Invoke-Native -Exe $PY -ArgList @($script, 'run', '--db', $HOSTDIR, '--config', $PILOT_TOML, '--threads', "$PrepThreads") -Log $log
        if ($c -eq 1) { throw "some hosts are not finished yet (prepare_hosts.py exit code 1); run again to resume. See $log" }
        if ($c -ne 0) { throw "prepare_hosts.py setup error (exit code $c); see $log" }
    }
    Must -Exe $PY -ArgList @($script, 'plan', '--db', $HOSTDIR) -Log $log -What 'prepare_hosts.py plan'
}

Add-Step 'genome-ani' 'prep' 'Catalog and sketch the published algal genomes for the genome-level novelty check, then set [ani] db in pilot.toml (genome_ani)' {
    $log = Join-Path $LOGS 'genome-ani.log'
    $src = Join-Path $AL 'genome_ani\src'
    if (-not (Test-Path -LiteralPath $src)) { throw "no ${src}: run step algae-repo (git pull) first" }
    if (-not (Test-Path -LiteralPath $PILOT_TOML)) { throw "no ${PILOT_TOML}: run step pilot-toml first" }
    $ani = Join-Path $DB 'genome_ani'
    $env:PYTHONPATH = $src; $env:PYTHONIOENCODING = 'utf-8'
    if (-not (Test-Path -LiteralPath (Join-Path $ani 'catalog.tsv'))) {
        # --extend default: one genome per 95% ANI group of the Cyanidiales on top of one per species name
        Must -Exe $PY -ArgList @('-m', 'genome_ani', 'catalog', '--db', $ani, '--extend', 'default') -Log $log -What 'genome_ani catalog'
    }
    # fetch resumes: a second pass retries only the genomes that failed (network hiccups).
    # Genomes that still fail (withdrawn assemblies and the like) are left out with a warning,
    # so one bad genome cannot block the pilot; the count goes into the done marker.
    $c = 1; $pass = 0
    while ($c -eq 1 -and $pass -lt 2) {
        $pass++
        if ($pass -gt 1) { Say '  some genomes failed; retrying those in 60 s' 'Yellow'; Start-Sleep -Seconds 60 }
        $c = With-LowPriority { Invoke-Native -Exe $PY -ArgList @('-m', 'genome_ani', 'fetch', '--db', $ani, '--threads', "$PrepThreads") -Log $log }
        if ($c -ne 0 -and $c -ne 1) { throw "genome_ani fetch failed (exit code $c); see $log" }
    }
    $failed = 0
    if ($c -eq 1) {
        if (-not (Test-Path -LiteralPath (Join-Path $ani 'index.json'))) { throw "genome_ani fetch built no index; see $log" }
        $ft = Join-Path $ani 'fetch_failures.tsv'
        if (Test-Path -LiteralPath $ft) { $failed = @(Get-Content -LiteralPath $ft | Select-Object -Skip 1 | Where-Object { $_.Trim() }).Count }
        $total = @(Get-Content -LiteralPath (Join-Path $ani 'catalog.tsv') | Select-Object -Skip 1 | Where-Object { $_.Trim() }).Count
        $cap = [math]::Max(10, [math]::Floor($total * 0.02))
        if ($failed -gt $cap) { throw "${failed} of ${total} genomes failed to fetch or sketch (more than ${cap}), so the novelty check would miss too many; likely an NCBI or network problem. Run this step again later; see ${ft}" }
        Say "  WARNING: ${failed} genome(s) still failed after two passes and are left out (listed in ${ft}). To retry them later: delete $(Marker 'genome-ani') and run -Step genome-ani." 'Yellow'
    }
    Must -Exe $PY -ArgList @('-m', 'genome_ani', 'info', '--db', $ani) -Log $log -What 'genome_ani info'
    Must -Exe $PY -ArgList @((Join-Path $PSScriptRoot 'helpers\set_ani_toml.py'), $PILOT_TOML, $src, $ani) -Log $log -What 'set [ani] db in pilot.toml'
    return @{ ani_failed = $failed }
}

Add-Step 'ani-cyanidiales' 'prep' 'Add the Cyanidiales 95% ANI group genomes to a genome ANI catalog built before they were listed (genome_ani extend, then fetch: at most 10 NCBI downloads, about 0.15 GB)' {
    $log = Join-Path $LOGS 'ani-cyanidiales.log'
    $src = Join-Path $AL 'genome_ani\src'
    $ani = Join-Path $DB 'genome_ani'
    if (-not (Test-Path -LiteralPath (Join-Path $ani 'catalog.tsv'))) { throw "no catalog in ${ani}: run step genome-ani first (it now includes these genomes)" }
    $env:PYTHONPATH = $src; $env:PYTHONIOENCODING = 'utf-8'
    $a = @('-m', 'genome_ani', 'extend', '--db', $ani)
    if ($NcbiApiKey) { $a += @('--api-key', $NcbiApiKey) }
    Must -Exe $PY -ArgList $a -Log $log -What 'genome_ani extend'
    # one download at a time: a handful of small genomes, no need to press NCBI
    $c = With-LowPriority { Invoke-Native -Exe $PY -ArgList @('-m', 'genome_ani', 'fetch', '--db', $ani, '--threads', "$PrepThreads", '--downloads', '1') -Log $log }
    if ($c -ne 0) { throw "genome_ani fetch did not finish (exit code $c); run this step again to retry only what failed. See $log" }
    Must -Exe $PY -ArgList @('-m', 'genome_ani', 'info', '--db', $ani) -Log $log -What 'genome_ani info'
    Say '  Re-run the ANI check on finished jobs with: python -m pilot_runner ani --config pilot.toml --redo' 'Green'
}

# ---------------- pilot track: config, smoke checks, batch 4a, controls, forecast
Add-Step 'pilot-config' 'pilot' 'Check that every database, sketch and command pilot.toml names exists' {
    $log = Join-Path $LOGS 'pilot-config.log'
    $pre = @('pilot-toml', 'tools', 'pydeps', 'qc-db', 'pr2-refs', 'rbcl-apply', 'busco-rhodophyta', 'host-sketches', 'genome-ani')
    if (-not $PilotWithoutWp4) { $pre = @('wp4-merge') + $pre }
    $need = $pre | Where-Object { -not (Test-Done $_) }
    if ($need) { Gate "The pilot needs these steps first: $($need -join ', '). Run them (-Track prep, -Track solver), then this again." }
    if ($PilotWithoutWp4) {
        foreach ($n in ($Steps | Where-Object { $_.Track -eq 'solver' } | ForEach-Object { $_.Name })) {
            $l = Use-Lock $n; $l.Dispose()          # throws if a solver window is busy: it would switch branches under the pilot
        }
        Use-Branch 'windows-port'
        Build-Crates $log
        Say '  -PilotWithoutWp4: the pilot runs on windows-port without package 4 (blunt 150 Mb cap)' 'Yellow'
    }
    New-Item -ItemType Directory -Force 'C:\AlgaePilot\scratch', 'C:\AlgaePilot\solver_scratch', (Join-Path $Data 'pilot') | Out-Null
    $res = (& $PY (Join-Path $PSScriptRoot 'helpers\check_pilot_toml.py') $PILOT_TOML | Out-String).Trim()
    Add-Content -LiteralPath $log -Value $res -Encoding UTF8
    if ($res -ne 'OK') { Gate "pilot.toml ($PILOT_TOML) is not ready:`n$res`nRun the steps named, then this again." }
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
    $hlog = Join-Path $LOGS 'smoke_bm-graph-help.log'
    Remove-Item -LiteralPath $hlog -ErrorAction SilentlyContinue
    Invoke-Native -Exe $bmg -ArgList @('--help') -Log $hlog | Out-Null
    $help = Get-Content -LiteralPath $hlog -Raw
    $missing = @('--max-bases', '--max-ram-gb', '--threads', '--pairs', '--out') | Where-Object { $help -notmatch [regex]::Escape($_) }
    if ($missing) { Gate "bm-graph --help does not list $($missing -join ', '). Fix [commands] assemble in pilot.toml to the real flag names (see $hlog), then run again." }
    $env:PYTHONPATH = $src; $env:PATH = "$BIOBIN$SEP$(Get-MafftDir)$SEP$env:PATH"
    Must -Exe $PY -ArgList @('-m', 'pilot_runner', 'check', '--config', $PILOT_TOML) -Log $log -What 'pilot_runner check'
    $plog = Join-Path $LOGS 'smoke_plan.log'
    Remove-Item -LiteralPath $plog -ErrorAction SilentlyContinue
    Must -Exe $PY -ArgList @('-m', 'pilot_runner', 'plan', '--config', $PILOT_TOML, '--slice', 'E') -Log $plog -What 'pilot_runner plan'
    $plan = Get-Content -LiteralPath $plog -Raw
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

if ($Step -and -not ($Steps | Where-Object { $_.Name -eq $Step })) { throw "no step named $Step (run -List)" }

if ($Redo -and -not $List) {
    foreach ($r in $Redo) {
        $m = Marker "wp4-tests__$r"
        if (-not (Test-Path -LiteralPath $m)) { throw "no finished run wp4-tests__$r (names are <label>__<tier>, as in work\runbook\done)" }
        Remove-Item -LiteralPath $m -Force
    }
    foreach ($n in 'wp4-tests', 'wp4-evaluate', 'wp4-h1', 'wp4-finish') { Remove-Item -LiteralPath (Marker $n) -ErrorAction SilentlyContinue }
    Say "will redo $($Redo -join ', '), then evaluate again"
}

if ($From -and -not $List) {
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
            if (@($info) -contains 'SKIP') { Say "$($s.Name): skipped for now (not marked done)" 'Yellow'; continue }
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
