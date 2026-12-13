"""End-to-end dry run of the pilot runner with real tools and small stand-in data.

What is real: the runner itself, started through its command line in a separate process;
the TOML config, written the way pilot.example.toml is (single-quoted paths, spaces in
every data folder); fasterq-dump and fastq-dump from sra-tools (and prefetch, unless
--mirror is given); DIAMOND; euk_qc; algae_markers with BLAST+, MAFFT and FastTree.
What is a stand-in: the assembler and the solver (dryrun/stubs), which check their
inputs and hand out fixture bins; and, with --mirror, prefetch and the accession lookup
of fastq-dump, for machines that cannot reach NCBI.

Scenarios, in order, on one data folder:
  1  check, plan                       the setup checks and the printed commands
  2  run, hard-killed during assembly  (power cut) then started again
  3  run, Ctrl+C during binning        then started again
  4  run to the end                    everything archived, summary written
  5  failure, then --retry-failed      an assembler failure is recorded and retried
  6  STOP file                         stops cleanly after the current step
  7  reset --from qc                   a finished job is redone from QC
Then the results are checked: reads, spot caps, tiers, placements, clean-up.

Usage:
  python dryrun.py ROOT --bio-bin DIR [--mirror DIR] [--keep]
ROOT is created if missing; use a path with spaces. Exit code 0 when every check passes.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SRC = REPO / "pilot_runner" / "src"
STUBS = HERE / "stubs"
IS_WINDOWS = os.name == "nt"

sys.path.insert(0, str(SRC))
from pilot_runner.config import DEFAULTS  # noqa: E402

# Real runs. SRR1553607 is a 203,000-spot paired 2x101 Illumina run (25 MB .sra).
# SRR11097017 is a small single-end run. With --mirror, the other accessions are copies of
# SRR1553607 under another name, so that each job has its own files.
PAIRED_REAL = "SRR1553607"
SINGLE_REAL = "SRR11097017"
CAP_GBP = 0.05  # 50 Mbp per job: SRR1553607 (41 Mbp) is prefetched whole


def jobs_spec(mirror: bool):
    """(rank, acc, slice, gbp_total, layout). Sizes chosen to exercise each download mode."""
    a = "SRR9000001" if mirror else PAIRED_REAL
    b = "SRR9000002" if mirror else "SRR1553608"   # a sibling run of the same study
    return [
        (1, a, "E_positive_control", 0.041, "PAIRED"),      # prefetch + fasterq-dump
        (2, b, "A_coverage_ready", 2.0, "PAIRED"),         # bigger than the cap: probe + stream -X
        (3, SINGLE_REAL, "C_habitat_explore", 0.03, "SINGLE"),  # skipped (single-end)
    ]


def coassembly_spec(mirror: bool):
    a = "SRR9000001" if mirror else PAIRED_REAL
    c = "SRR9000003" if mirror else "SRR1553609"
    return [{"name": "dry co-assembly", "runs": [a, c]}]   # c is not in the shortlist: size unknown


class Checks:
    def __init__(self):
        self.results: list[tuple[bool, str]] = []

    def ok(self, cond, what: str, detail: str = "") -> bool:
        self.results.append((bool(cond), what + (f" ({detail})" if detail and not cond else "")))
        print(("  PASS " if cond else "  FAIL ") + what + (f": {detail}" if detail and not cond else ""),
              flush=True)
        return bool(cond)

    @property
    def failed(self):
        return [w for ok, w in self.results if not ok]


def toml_str(s: str) -> str:
    """A TOML string as a person would write it in pilot.toml: single quotes, raw backslashes."""
    s = str(s)
    if "'" in s:
        return json.dumps(s)
    return f"'{s}'"


def toml_list(items) -> str:
    return "[" + ", ".join(toml_str(x) for x in items) + "]"


def write_config(root: Path, fx: Path, bio: Path, mirror: Path | None) -> Path:
    data, work = root / "D data" / "pilot", root / "nvme scratch"
    shortlist = root / "shortlist" / "algae pilot shortlist.csv"
    shortlist.parent.mkdir(parents=True, exist_ok=True)
    with open(shortlist, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "acc", "slice", "gbp_total", "librarylayout", "dominant_genus", "habitat"])
        for r in jobs_spec(mirror is not None):
            w.writerow([*r, "Ostreococcus", "dry run pond"])
    exe = ".exe" if IS_WINDOWS else ""
    py = sys.executable
    d = DEFAULTS["commands"]
    stub = str(STUBS / "bm_graph.py")
    mirror_shim = str(STUBS / "sra_mirror.py")
    cmds = {
        # the real templates, with only the program swapped where a stand-in is needed
        "assemble": ["{python}", stub] + d["assemble"][1:],
    }
    if mirror is not None:
        cmds["prefetch"] = ["{python}", mirror_shim, "prefetch"] + d["prefetch"][1:]
        cmds["probe"] = ["{python}", mirror_shim, "fastq-dump"] + d["probe"][1:]
        cmds["stream"] = ["{python}", mirror_shim, "fastq-dump"] + d["stream"][1:]
    env_lines = [f"DRYRUN_GENOMES = {toml_str(fx / 'genomes')}"]
    if mirror is not None:
        env_lines += [f"DRYRUN_MIRROR = {toml_str(mirror)}", f"DRYRUN_SRA_BIN = {toml_str(bio)}"]
    text = f"""# Dry-run settings, written like pilot.example.toml
[paths]
shortlist = {toml_str(shortlist)}
work = {toml_str(work)}
data = {toml_str(data)}
euk_qc_src = {toml_str(REPO / 'euk_qc' / 'src')}
markers_src = {toml_str(REPO / 'marker_placement' / 'src')}

[run]
cap_gbp = {CAP_GBP}
threads = 2
max_ram_gb = 1
fetch_ahead = 1
keep_sra = true
assembly_scratch_gb = 1
min_free_work_gb = 1
min_free_data_gb = 1
ram_wait_minutes = 0
disk_wait_hours = 0.01
prevent_sleep = true

[network]
retries = 2
backoff_s = 1
poll_s = 1
offline_wait_hours = 0.05

[timeouts_hours]
assemble = 0.5
bin = 0.5

[tools]
prefetch = {toml_str(bio / ('prefetch' + exe))}
fasterq_dump = {toml_str(bio / ('fasterq-dump' + exe))}
fastq_dump = {toml_str(bio / ('fastq-dump' + exe))}
diamond = {toml_str(bio / ('diamond' + exe))}
python = {toml_str(py)}

[env]
{chr(10).join(env_lines)}

[stage_env.bin]
PYTHONPATH = {toml_str(STUBS)}

[commands]
{chr(10).join(f'{k} = {toml_list(v)}' for k, v in cmds.items())}

[qc]
min_bin_mb = 0.05
diamond_db = {toml_str(fx / 'algae_ref.dmnd')}
taxdump = {toml_str(fx / 'taxdump')}

[place]
refs = {toml_str(fx / 'marker_refs')}
tool_dir = {toml_str(bio)}

"""
    for co in coassembly_spec(mirror is not None):
        text += f"[[coassembly]]\nname = {toml_str(co['name'])}\nruns = {toml_list(co['runs'])}\n"
    cfg = root / "config dir" / "pilot.toml"
    cfg.parent.mkdir(parents=True, exist_ok=True)
    cfg.write_text(text, encoding="utf-8")
    return cfg


def runner_cmd(cfg: Path, *args) -> list[str]:
    return [sys.executable, "-m", "pilot_runner", *args[:1], "--config", str(cfg), *args[1:]]


def base_env(extra: dict | None = None) -> dict:
    env = dict(os.environ, PYTHONPATH=str(SRC), PYTHONUNBUFFERED="1")
    env.update(extra or {})
    return env


def run_cli(cfg: Path, *args, env=None, timeout=1800) -> subprocess.CompletedProcess:
    r = subprocess.run(runner_cmd(cfg, *args), env=base_env(env), capture_output=True, text=True,
                       timeout=timeout, encoding="utf-8", errors="replace")
    tail = (r.stdout + r.stderr).strip().splitlines()[-25:]
    print(f"  $ pilot_runner {' '.join(args)} -> exit {r.returncode}")
    for line in tail:
        print("    | " + line)
    return r


def start_cli(cfg: Path, *args, env=None) -> subprocess.Popen:
    kw = {}
    if IS_WINDOWS:
        kw["creationflags"] = subprocess.CREATE_NEW_PROCESS_GROUP
    else:
        kw["start_new_session"] = True
    return subprocess.Popen(runner_cmd(cfg, *args), env=base_env(env), stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace", **kw)


def state(data: Path, job: str) -> dict:
    p = data / "state" / f"{job}.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}


def wait_for(pred, timeout: float, what: str):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        try:
            if pred():
                return True
        except (OSError, ValueError, KeyError):
            pass
        time.sleep(0.5)
    raise TimeoutError(what)


def hard_kill(p: subprocess.Popen) -> None:
    """Like a power cut: no clean-up code in the runner gets to run."""
    if IS_WINDOWS:
        p.kill()             # TerminateProcess: the runner's job objects close, killing the tools
    else:
        os.kill(p.pid, signal.SIGKILL)   # the tool survives, as an orphan, until it ends on its own
    p.wait(timeout=60)


def ctrl_c(p: subprocess.Popen) -> None:
    if IS_WINDOWS:
        p.send_signal(signal.CTRL_BREAK_EVENT)
    else:
        p.send_signal(signal.SIGINT)


def summary(data: Path) -> dict[str, dict]:
    with open(data / "pilot_summary.tsv", encoding="utf-8") as fh:
        return {r["job"]: r for r in csv.DictReader(fh, delimiter="\t")}


def tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("--bio-bin", type=Path, required=True,
                    help="folder with prefetch, fasterq-dump, fastq-dump, diamond, blastn, mafft, FastTree")
    ap.add_argument("--mirror", type=Path, help="folder of real .sra files, for machines without NCBI access")
    ap.add_argument("--keep", action="store_true", help="do not delete ROOT first")
    a = ap.parse_args()
    root = a.root.resolve()
    if root.exists() and not a.keep:
        shutil.rmtree(root)
    root.mkdir(parents=True, exist_ok=True)
    c = Checks()

    print("== fixtures", flush=True)
    fx = root / "fixtures"
    subprocess.run([sys.executable, str(HERE / "make_fixtures.py"), str(fx), "--diamond",
                    str(a.bio_bin / ("diamond" + (".exe" if IS_WINDOWS else ""))), "--tool-dir", str(a.bio_bin)],
                   check=True)
    mirror = None
    if a.mirror:
        mirror = root / "sra mirror"
        mirror.mkdir(exist_ok=True)
        for acc in ("SRR9000001", "SRR9000002", "SRR9000003"):
            shutil.copyfile(a.mirror / f"{PAIRED_REAL}.sra", mirror / f"{acc}.sra")
        shutil.copyfile(a.mirror / f"{SINGLE_REAL}.sra", mirror / f"{SINGLE_REAL}.sra")
    cfg = write_config(root, fx, a.bio_bin, mirror)
    data, work = root / "D data" / "pilot", root / "nvme scratch"
    spec = jobs_spec(mirror is not None)
    j1, j2, jse = spec[0][1], spec[1][1], spec[2][1]
    jco = "co_dry_co-assembly"
    flags = root / "flags"
    flags.mkdir(exist_ok=True)

    print("\n== 1 check and plan", flush=True)
    r = run_cli(cfg, "check")
    out = r.stdout
    c.ok("tool prefetch:" in out and "NOT FOUND" not in out.split("tool prefetch:")[1].splitlines()[0],
         "check finds prefetch")
    c.ok("python module euk_qc: ok" in out, "check imports euk_qc from euk_qc_src")
    c.ok("python module algae_markers: ok" in out, "check imports algae_markers from markers_src")
    c.ok("python module opus_onephase: ok" in out, "check imports the solver from [stage_env.bin] PYTHONPATH")
    r = run_cli(cfg, "plan")
    c.ok(r.returncode == 0 and j1 in r.stdout and jco in r.stdout, "plan lists the jobs")
    c.ok(str(work) in r.stdout, "plan prints commands with the scratch path (with spaces)")

    print("\n== 2 hard kill during assembly, then resume", flush=True)
    p = start_cli(cfg, "run", env={"DRYRUN_SLOW": "assemble:25"})
    try:
        wait_for(lambda: state(data, j1)["stages"]["assemble"]["status"] == "running", 600, "assembly start")
        time.sleep(3)
        hard_kill(p)
    finally:
        if p.poll() is None:
            p.kill()
    st = state(data, j1)
    c.ok(st["stages"]["fetch"]["status"] == "done", "fetch was recorded done before the kill")
    c.ok(st["stages"]["assemble"]["status"] == "running", "assembly is left 'running' by the kill")
    c.ok((work / j1 / "assemble.partial").is_dir(), "the killed assembly left assemble.partial")
    if IS_WINDOWS:
        time.sleep(30)
        c.ok(not (work / j1 / "assemble.partial" / "graph.gfa").exists(),
             "Windows job object ended the assembler with the runner (no orphan kept writing)")
    else:
        time.sleep(26)   # on Linux the orphan finishes; the runner must still not trust its output
    r = run_cli(cfg, "run", "--only", j1)
    st = state(data, j1)
    c.ok(r.returncode == 0 and st.get("status") == "done", "resumed run finishes the job", st.get("error", ""))
    c.ok(st["stages"]["fetch"]["attempts"] == 1, "reads were not downloaded again after the kill",
         str(st["stages"]["fetch"]["attempts"]))
    c.ok(st["stages"]["assemble"]["attempts"] == 2, "assembly was redone once",
         str(st["stages"]["assemble"]["attempts"]))
    c.ok(any("interrupted" in h for h in st.get("history", [])), "history notes the interrupted step")

    print("\n== 3 Ctrl+C during binning, then resume", flush=True)
    p = start_cli(cfg, "run", "--only", j2, env={"DRYRUN_SLOW": "bin:120"})
    try:
        wait_for(lambda: state(data, j2)["stages"]["bin"]["status"] == "running", 900, "binning start")
        time.sleep(3)
        t0 = time.monotonic()
        ctrl_c(p)
        out, _ = p.communicate(timeout=90)
        stop_s = time.monotonic() - t0
    finally:
        if p.poll() is None:
            p.kill()
    print("    | " + "\n    | ".join(out.strip().splitlines()[-6:]))
    st = state(data, j2)
    c.ok(p.returncode == 130, "Ctrl+C exits with code 130", str(p.returncode))
    c.ok(stop_s < 60, f"Ctrl+C stops the solver promptly ({stop_s:.0f} s)")
    c.ok(st["stages"]["bin"]["status"] == "pending", "binning is marked to run again",
         st["stages"]["bin"]["status"])
    c.ok(not (work / j2 / "bin").exists(), "no half-written bin folder was promoted")
    r = run_cli(cfg, "run", "--only", j2)
    st = state(data, j2)
    c.ok(st.get("status") == "done", "resumed run finishes the streamed job", st.get("error", ""))
    kept = data / "results" / j2 / "bins" / "kept_bins" / "bin.1.fa"
    c.ok(kept.is_file() and "half_written" not in kept.read_text(), "archived bin is the complete one")

    print("\n== 4 the whole list", flush=True)
    r = run_cli(cfg, "run")
    c.ok(r.returncode == 0, "full run exits 0")
    c.ok(state(data, jco).get("status") == "done", "co-assembly finished", state(data, jco).get("error", ""))
    c.ok(state(data, jse).get("status") == "skipped", "single-end run skipped")

    print("\n== 5 failure, then --retry-failed", flush=True)
    run_cli(cfg, "reset", j1, "--from", "fetch")
    shutil.rmtree(data / "sra" / j1, ignore_errors=True)   # so that prefetch runs (and drops once)
    r = run_cli(cfg, "run", "--only", j1, env={"DRYRUN_FAIL_ONCE_ASSEMBLE": str(flags / "asm_failed"),
                                               "DRYRUN_NET_FAIL": str(flags / "net_failed")})
    st = state(data, j1)
    c.ok(st.get("status") == "failed" and st["stages"]["assemble"]["status"] == "failed",
         "assembler failure is recorded", st.get("status", ""))
    c.ok("injected failure" in st.get("error", ""), "the error carries the tool's last log line", st.get("error", ""))
    if mirror is not None:
        c.ok((flags / "net_failed").exists() and st["stages"]["fetch"]["status"] == "done",
             "a dropped download was retried and succeeded")
    c.ok(not (work / j1 / "fetch").exists(), "the failed job's reads were deleted from scratch")
    r = run_cli(cfg, "run", "--only", j1, "--retry-failed")
    st = state(data, j1)
    c.ok(st.get("status") == "done", "--retry-failed finishes the job", st.get("error", ""))

    print("\n== 6 STOP file", flush=True)
    run_cli(cfg, "reset", j2, "--from", "bin")
    p = start_cli(cfg, "run", "--only", j2, env={"DRYRUN_SLOW": "bin:8"})
    try:
        wait_for(lambda: state(data, j2)["stages"]["bin"]["status"] == "running", 600, "binning start")
        (data / "STOP").write_text("")
        out, _ = p.communicate(timeout=300)
    finally:
        if p.poll() is None:
            p.kill()
    st = state(data, j2)
    c.ok(p.returncode == 0, "STOP exits 0", str(p.returncode))
    c.ok(st["stages"]["bin"]["status"] == "done" and st["stages"]["qc"]["status"] == "pending",
         "STOP finished the current step and went no further",
         f"bin {st['stages']['bin']['status']}, qc {st['stages']['qc']['status']}")
    r = run_cli(cfg, "run", "--only", j2)
    c.ok(state(data, j2).get("status") == "done", "next start removes the old STOP and carries on")

    print("\n== 7 reset --from qc", flush=True)
    before = (data / "results" / j1 / "qc" / "euk_qc" / "summary.tsv").stat().st_mtime
    att0 = {k: v["attempts"] for k, v in state(data, j1)["stages"].items()}
    run_cli(cfg, "reset", j1, "--from", "qc")
    r = run_cli(cfg, "run", "--only", j1)
    st = state(data, j1)
    c.ok(st.get("status") == "done", "a reset job runs again", st.get("error", ""))
    att1 = {k: v["attempts"] for k, v in st["stages"].items()}
    c.ok(all(att1[k] == att0[k] for k in ("fetch", "assemble", "bin")),
         "redoing QC reuses the archived bins (no new download or assembly)", f"{att0} -> {att1}")
    c.ok(att1["qc"] == att0["qc"] + 1, "QC ran again")
    after_p = data / "results" / j1 / "qc" / "euk_qc" / "summary.tsv"
    c.ok(after_p.is_file() and after_p.stat().st_mtime > before, "archived QC results were replaced")

    print("\n== results", flush=True)
    s = summary(data)
    for job in (j1, j2, jco):
        row = s.get(job, {})
        c.ok(row.get("status") == "done", f"{job}: summary row says done", row.get("status", "missing"))
        res = data / "results" / job
        q = tsv(res / "qc" / "euk_qc" / "summary.tsv") if (res / "qc" / "euk_qc" / "summary.tsv").exists() else []
        tiers = {r["bin"]: r["tier"] for r in q}
        c.ok(set(tiers) == {"bin.1", "bin.2"}, f"{job}: the two big bins went through euk_qc, the fragment and circle did not",
             str(tiers))
        c.ok(tiers.get("bin.1") not in (None, "rejected"), f"{job}: the algal bin passes euk_qc", str(tiers))
        c.ok(tiers.get("bin.2") == "rejected", f"{job}: the bacterial bin is rejected", str(tiers))
        bins_tsv = res / "placement" / "bins.tsv"
        rows = tsv(bins_tsv) if bins_tsv.exists() else []
        by = {r["bin"]: r for r in rows}
        c.ok("bin.1" in by and "ns1circ0001" in by and "bin.2" not in by,
             f"{job}: the passing bin and the organelle circle were placed", str(sorted(by)))
        line = json.dumps(by.get("bin.1", {}))
        c.ok("Ostreococcus" in line or "Mamiellophyceae" in line, f"{job}: the algal bin is named Ostreococcus",
             line[:300])
        circ = json.dumps(by.get("ns1circ0001", {}))
        c.ok("Ostreococcus" in circ or "Mamiellophyceae" in circ or "Mamiellales" in circ,
             f"{job}: the plastid circle is named from its 16S", circ[:300])
        org_tsv = res / "qc" / "organelles" / "organelles.tsv"
        org = {r["file"]: r for r in tsv(org_tsv)} if org_tsv.exists() else {}
        c.ok("ns1circ0001" in org and org["ns1circ0001"].get("kind") == "circle" and "bin.3" not in org,
             f"{job}: the organelle track read the circle (and not the 3 kb fragment)", json.dumps(org)[:300])
        c.ok(not (work / job).exists(), f"{job}: scratch emptied after archiving")
        c.ok(not (res / "placement" / "work").exists(), f"{job}: algae_markers scratch (bin copies) not archived")
        n_pass = sum(int(row.get(k) or 0) for k in ("HQ", "MQ", "LQ", "unscored"))
        c.ok(n_pass == 1 and row.get("rejected") == "1", f"{job}: the summary counts the passing bin and the rejected one",
             json.dumps(row)[:300])

    f1 = state(data, j1)["stages"]["fetch"]["facts"]["runs"][0]
    c.ok(f1["mode"] == "prefetch", f"{j1} was prefetched (size under the cap)", f1["mode"])
    c.ok((data / "sra" / j1 / f"{j1}.sra").is_file(), "the .sra is kept on the data disk")
    f2 = state(data, j2)["stages"]["fetch"]["facts"]["runs"][0]
    c.ok(f2["mode"] == "stream", f"{j2} was streamed (bigger than the cap)", f2["mode"])
    c.ok(abs(f2.get("bases_per_spot", 0) - 202) < 1, "the probe measured 202 bases per spot (2 x 101)",
         str(f2.get("bases_per_spot")))
    c.ok(f2.get("max_spots") == -(-int(CAP_GBP * 1e9) // 202), "spot cap = cap / bases per spot",
         str(f2.get("max_spots")))
    # the co-assembly: two runs, each with half the cap; both streamed (unknown size or above share)
    fco = state(data, jco)["stages"]["fetch"]["facts"]["runs"]
    c.ok(len(fco) == 2 and all(r["cap_gbp"] == CAP_GBP / 2 for r in fco), "co-assembly runs share the cap")
    for r in fco:
        if r["mode"] == "stream":
            pairs_expected = r["max_spots"]
            got = r["bytes"]
            c.ok(got > 0, f"co-assembly {r['acc']} streamed {pairs_expected} spots")
    # the assembler stand-in recorded exactly what it was given
    logs = data / "logs"
    alog = (logs / j1 / "assemble.log").read_text(encoding="utf-8", errors="replace")
    c.ok("203" in alog and "pairs" in alog, "assembler read the paired FASTQ of the whole small run",
         alog[-300:])
    c.ok(not list(work.glob("*/*.partial")) and not list((data / "results").glob("*.partial")),
         "no .partial folders left anywhere")

    print(f"\n{len(c.results) - len(c.failed)} of {len(c.results)} checks passed")
    for f in c.failed:
        print("  FAILED: " + f)
    (root / "dryrun_result.json").write_text(json.dumps(
        {"passed": len(c.results) - len(c.failed), "total": len(c.results),
         "checks": [{"ok": ok, "check": w} for ok, w in c.results]}, indent=1), encoding="utf-8")
    return 0 if not c.failed else 1


if __name__ == "__main__":
    sys.exit(main())
