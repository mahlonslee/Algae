"""Command line.

  python -m pilot_runner check  --config pilot.toml      check tools, folders, disks, network
  python -m pilot_runner plan   --config pilot.toml      list the jobs and the commands they will run
  python -m pilot_runner run    --config pilot.toml      run (or resume) the pilot
  python -m pilot_runner status --config pilot.toml      where every job stands
  python -m pilot_runner reset  --config pilot.toml JOB --from STEP   redo a job from a step
  python -m pilot_runner report --config pilot.toml      per-bin and per-sample results and the roll-up
  python -m pilot_runner controls --config pilot.toml    pass/fail for the four positive controls
  python -m pilot_runner ani    --config pilot.toml      genome ANI check for finished jobs that lack it
  python -m pilot_runner autostart --config pilot.toml   print the command that restarts the runner at log-on
  python -m pilot_runner run --until assemble --config cloud.toml    cloud machine: assemble and export graphs only
  python -m pilot_runner import-graphs --from DIR --config pilot.toml  PC: take those graphs, start at binning
"""

from __future__ import annotations

import argparse
import logging
import os
import shutil
import subprocess
import sys
from pathlib import Path

from . import __version__
from .config import Config, ConfigError, load_config, trim_wanted
from .jobs import build_jobs, select_jobs
from .report import write_summary
from .results import write_report
from .runner import Runner, acquire_batch_lock
from .stages import fetch_estimate_gb, fetch_mode, run_ani
from .state import STAGES, StateStore
from .system import available_ram_gb, free_gb, network_up

log = logging.getLogger("pilot_runner")


def setup_logging(cfg: Config | None, verbose: bool = False, worker_job: str | None = None) -> None:
    root = logging.getLogger("pilot_runner")
    root.setLevel(logging.DEBUG if verbose else logging.INFO)
    root.handlers.clear()
    fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", "%Y-%m-%d %H:%M:%S")
    h = logging.StreamHandler(sys.stdout)
    h.setFormatter(fmt)
    root.addHandler(h)
    if cfg is not None:
        # a worker logs beside its job's tool logs, so workers never share a log file
        folder = cfg.logs_dir / worker_job if worker_job else cfg.logs_dir
        folder.mkdir(parents=True, exist_ok=True)
        fh = logging.FileHandler(folder / "runner.log", encoding="utf-8")
        fh.setFormatter(fmt)
        root.addHandler(fh)


def _jobs(cfg: Config, a):
    jobs = build_jobs(cfg)
    return jobs, select_jobs(jobs, cfg, only=a.only or None, slices=a.slice or None,
                             limit=a.limit, no_coassembly=a.no_coassembly)


def _which(tool: str) -> str | None:
    if not tool:
        return None
    p = Path(tool)
    if p.is_file():
        return str(p)
    return shutil.which(tool)


def cmd_check(cfg: Config, a) -> int:
    problems, notes = [], []
    jobs, sel = _jobs(cfg, a)
    notes.append(f"shortlist: {len(jobs)} jobs, {len(sel)} selected")
    for key in ("work", "data"):
        p = cfg.path(key)
        try:
            p.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            problems.append(f"[paths] {key} {p}: {exc}")
            continue
        notes.append(f"{key}: {p} ({free_gb(p):.0f} GB free)")
    if cfg.work and cfg.data and free_gb(cfg.work) < float(cfg.run["assembly_scratch_gb"]) + \
            float(cfg.run["min_free_work_gb"]) + float(cfg.run["cap_gbp"]) * float(cfg.run["fastq_gb_per_gbp"]):
        problems.append("work disk has less free space than one job needs (FASTQ + assembly scratch + reserve)")
    ram = available_ram_gb()
    if ram is not None:
        notes.append(f"RAM available now: {ram:.0f} GB (assembly asks for {cfg.run['max_ram_gb']})")
    for name in ("prefetch", "fasterq_dump", "fastq_dump", "bm_graph", "python"):
        hit = _which(cfg.tool(name))
        (notes if hit else problems).append(f"tool {name}: {hit or 'NOT FOUND: ' + cfg.tool(name)}")
    if trim_wanted(cfg.run) and (cfg.raw["commands"].get("trim") or [""])[0] == "{fastp}":
        hit = _which(cfg.tool("fastp"))
        (notes if hit else problems).append(f"tool fastp ([run] adapter_trim): {hit or 'NOT FOUND: ' + cfg.tool('fastp')}")
    q = cfg.raw["qc"]
    if q["diamond_db"]:
        hit = _which(cfg.tool("diamond"))
        (notes if hit else problems).append(f"tool diamond: {hit or 'NOT FOUND'}")
    for key in ("diamond_db", "taxdump", "lineages", "organelle_subjects", "marker_list", "euk_qc_config"):
        if q[key] and not Path(q[key]).exists():
            problems.append(f"[qc] {key}: {q[key]} does not exist")
    if not q["diamond_db"]:
        notes.append("WARNING: [qc] diamond_db not set; the eukaryote check will run without taxon votes")
    if not q["taxdump"] and not q["lineages"] and q["diamond_db"]:
        problems.append("[qc] needs taxdump or lineages to read DIAMOND hits")
    _check_markers(cfg, notes, problems)
    hcfg = cfg.raw["host"]
    used = set(hcfg["default"])
    for table in ("by_habitat", "by_job"):
        for names in hcfg[table].values():
            used |= set(names)
    for name, path in sorted(hcfg["sketches"].items()):
        if not Path(path).is_file():
            (problems if name in used else notes).append(f"[host.sketches] {name}: {path} does not exist")
    if used:
        notes.append(f"host genomes screened: {', '.join(sorted(used))} "
                     f"(default: {', '.join(hcfg['default']) or 'none'})")
    else:
        notes.append("WARNING: no [host] sketches in use; host DNA is caught only by protein votes")
    refs = cfg.raw["place"]["refs"]
    if refs and not Path(refs).is_dir():
        problems.append(f"[place] refs: {refs} is not a folder")
    if not refs:
        notes.append("WARNING: [place] refs not set; tree placement will be skipped")
    ani_db = cfg.raw["ani"]["db"]
    if ani_db and not (Path(ani_db) / "index.json").is_file():
        problems.append(f"[ani] db: {ani_db} has no index (python -m genome_ani fetch / index)")
    if not ani_db:
        notes.append("WARNING: [ani] db not set; no genome-level (ANI) novelty check")
    mods = [("qc", "euk_qc"), ("place", "algae_markers"), ("bin", "opus_onephase")]
    if used:
        mods.insert(1, ("qc", "host_filter"))
    if ani_db:
        mods.insert(-1, ("place", "genome_ani"))
    for stage, mod in mods:
        env = dict(os.environ)
        env.update(cfg.env_for(stage))
        r = subprocess.run([cfg.tool("python"), "-c", f"import {mod}"], env=env, capture_output=True, text=True)
        (notes if r.returncode == 0 else problems).append(
            f"python module {mod}: {'ok' if r.returncode == 0 else 'cannot import (' + (r.stderr.strip().splitlines() or ['?'])[-1] + ')'}")
    up = network_up(cfg.raw["network"]["check_hosts"])
    (notes if up else problems).append(f"network: {'up' if up else 'DOWN'}")
    for n in notes:
        print("  " + n)
    for p in problems:
        print("  PROBLEM: " + p)
    print("ok" if not problems else f"{len(problems)} problem(s)")
    return 0 if not problems else 1


def _check_markers(cfg: Config, notes: list, problems: list) -> None:
    """The completeness scanner: without it every bin is graded 'unscored'."""
    if not cfg.has_command("markers"):
        notes.append("WARNING: no [commands] markers; completeness is not measured and every bin is 'unscored'")
        return
    cmd = cfg.raw["commands"]["markers"]
    if "scan-markers" not in cmd:
        if cfg.raw["qc"]["markers_format"] == "busco":
            notes.append("WARNING: [commands] markers is not euk_qc scan-markers but [qc] markers_format is "
                         "\"busco\" (the default); set markers_format = \"generic\" if it writes "
                         "marker<TAB>contig<TAB>start<TAB>end")
        return
    if cfg.raw["qc"]["markers_format"] != "busco":
        notes.append("WARNING: [qc] markers_format should be \"busco\" with euk_qc scan-markers "
                     "(the runner reads its tables as busco anyway)")
    lineages, scanner, i = [], None, 0
    while i < len(cmd):
        if cmd[i] == "--lineage":
            i += 1
            while i < len(cmd) and not str(cmd[i]).startswith("--"):
                lineages.append(str(cmd[i]))
                i += 1
            continue
        if cmd[i] == "--scanner" and i + 1 < len(cmd):
            scanner = str(cmd[i + 1])
        i += 1
    for lin in lineages:
        d = Path(lin)
        hmms = d / "hmms" if (d / "hmms").is_dir() else d
        n = len(list(hmms.glob("*.hmm"))) + len(list(hmms.glob("*.hmm.gz"))) if hmms.is_dir() else 0
        if not n:
            problems.append(f"[commands] markers: lineage set {lin} has no hmms\\*.hmm")
        elif not (hmms.parent / "scores_cutoff").is_file():
            problems.append(f"[commands] markers: lineage set {lin} has no scores_cutoff")
        else:
            kept = " (bacteria_blind.txt kept list)" if (hmms.parent / "bacteria_blind.txt").is_file() else ""
            notes.append(f"marker set {hmms.parent.name}: {n} profiles{kept}")
    names = [(Path(lin) if (Path(lin) / "hmms").is_dir() else Path(lin).parent).name.lower() for lin in lineages]
    if lineages and not any(n.startswith(("rhodophyta", "eukaryota")) for n in names):
        # batch 1: a whole Cyanidioschyzon genome read LQ (48.6%) on the stramenopiles set
        notes.append("WARNING: [commands] markers has no rhodophyta_odb12.2 set, so red algal bins are graded "
                     "on a green or diatom set and read far too low. Add D:\\Algae_Data\\busco\\x_rhodophyta\\"
                     "rhodophyta_odb12.2 to --lineage (pc_runbook step busco-rhodophyta)")
    roots = [Path(lin) if (Path(lin) / "hmms").is_dir() else Path(lin).parent for lin in lineages]
    kept_sets = [r.name for r in roots if (r / "bacteria_blind.txt").is_file()]
    if kept_sets and len(kept_sets) < len(lineages):
        notes.append(f"WARNING: only {', '.join(kept_sets)} of the marker sets have a bacteria_blind.txt kept "
                     "list; each bin keeps its best-scoring set, so the sets should be filtered alike")
    scanner = scanner or cfg.env_for("qc").get("BM_BM_SCG_M4") or os.environ.get("BM_BM_SCG_M4") or "bm-scg"
    hit = _which(scanner)
    (notes if hit else problems).append(f"marker scanner bm-scg: {hit or 'NOT FOUND: ' + scanner}")
    env = dict(os.environ)
    env.update(cfg.env_for("qc"))
    try:
        r = subprocess.run([cfg.tool("python"), "-c", "import pyhmmer"], env=env, capture_output=True, text=True)
    except OSError as exc:
        problems.append(f"python {cfg.tool('python')}: cannot run ({exc})")
        return
    notes.append("pyhmmer: ok, scanner hits are confirmed with HMMER" if r.returncode == 0 else
                 "WARNING: pyhmmer not installed (pip install pyhmmer); scanner hits are not confirmed "
                 "with HMMER, so duplication may read a little high")


def cmd_plan(cfg: Config, a) -> int:
    _all, sel = _jobs(cfg, a)
    own = sum(1 for j in sel if j.info.get("cap_source", "global") != "global")
    print(f"{len(sel)} jobs; reads capped at {cfg.run['cap_gbp']} Gbp per job"
          + (f"; {own} with a lower cap of their own (see the cap_gbp column)" if own else "") + "\n")
    print("rank\tjob\tslice\truns\tfetch\tfastq_gb_est\tcap_gbp\tcap_from")
    for j in sel:
        modes = ",".join(f"{r.acc}:{fetch_mode(cfg, r, alone=len(j.runs) == 1)}" for r in j.runs)
        print(f"{j.rank}\t{j.name}\t{j.slice}\t{len(j.runs)}\t{modes}\t{fetch_estimate_gb(cfg, j):.0f}"
              f"\t{j.cap_gbp:g}\t{j.info.get('cap_note') or 'global'}")
    if sel:
        j = sel[0]
        w = cfg.work / j.name
        r = j.runs[0]
        print(f"\nCommands for {j.name} (first run):")
        print("  fetch:   ", subprocess.list2cmdline(
            cfg.command("prefetch", acc=r.acc, sra_dir=cfg.sra_cache)) if fetch_mode(cfg, r, alone=len(j.runs) == 1) == "prefetch"
            else subprocess.list2cmdline(cfg.command("stream", acc=r.acc, max_spots="<N>", out=w / "fetch")))
        print("  assemble:", subprocess.list2cmdline(cfg.command(
            "assemble", job=j.name, out=w / "assemble", threads=cfg.run["threads"], pairs=f"{w}/fetch/{r.acc}_1.fastq,{w}/fetch/{r.acc}_2.fastq",
            singles="", reads_dir=w / "fetch", max_bases=int(j.cap_gbp * 1e9), max_ram_gb=cfg.run["max_ram_gb"],
            ram_target_gb=f'{float(cfg.run["max_ram_gb"]) * float(cfg.run["ram_target_fraction"]):.1f}')))
        print("  bin:     ", subprocess.list2cmdline(cfg.command("bin", graph=w / "assemble", out=w / "bin",
                                                                   threads=cfg.run["threads"])))
    return 0


def cmd_status(cfg: Config, a) -> int:
    jobs, sel = _jobs(cfg, a)
    store = StateStore(cfg.state_dir)
    counts: dict[str, int] = {}
    print("job\tstatus\t" + "\t".join(STAGES) + "\terror")
    for j in sel:
        st = store.load(j.name)
        counts[st["status"]] = counts.get(st["status"], 0) + 1
        if a.all or st["status"] != "pending" or any(st["stages"][s]["status"] != "pending" for s in STAGES):
            print(f"{j.name}\t{st['status']}\t" + "\t".join(st["stages"][s]["status"] for s in STAGES)
                  + f"\t{(st.get('error') or '')[:120]}")
    print("\n" + ", ".join(f"{v} {k}" for k, v in sorted(counts.items())))
    write_summary(cfg, jobs, store, refresh_report=False)  # the runner or 'report' refreshes it
    print(f"summary: {cfg.data / 'pilot_summary.tsv'}")
    return 0


def cmd_reset(cfg: Config, a) -> int:
    jobs = {j.name: j for j in build_jobs(cfg)}
    store = StateStore(cfg.state_dir)
    cfg.data.mkdir(parents=True, exist_ok=True)
    lock, why = acquire_batch_lock(cfg)
    if lock is None:
        print(f"the runner is working right now ({why}); stop it first (STOP file or Ctrl+C), then reset",
              file=sys.stderr)
        return 3
    for name in a.jobs:
        if name not in jobs:
            print(f"unknown job {name}", file=sys.stderr)
            lock.release()
            return 2
        if a.skip:
            store.update(name, lambda st: st.update(status="skipped", error="skipped by the user"))
        else:
            store.reset_from(name, a.step, "reset by the user")
        print(f"{name}: {'skipped' if a.skip else 'will redo from ' + a.step}")
    lock.release()
    return 0


def cmd_report(cfg: Config, a) -> int:
    jobs, sel = _jobs(cfg, a)
    out = write_report(cfg, sel, StateStore(cfg.state_dir), thresholds=a.thresholds, out=a.out)
    print(f"report: {out / 'pilot_report.html'}")
    print(f"        {out / 'pilot_samples.tsv'} (one row per sample), {out / 'pilot_bins.tsv'} (one row per bin)")
    return 0


def cmd_controls(cfg: Config, a) -> int:
    """Refresh the report and print the positive controls' verdict.
    Exit code 0: pass (warnings allowed), 1: a control failed, 3: no control has finished,
    5: no control in the selection."""
    # The whole report is refreshed (as after every job), so it is not cut down to slice E.
    jobs, sel = _jobs(cfg, a)
    rep: dict = {}
    out = write_report(cfg, sel, StateStore(cfg.state_dir), thresholds=a.thresholds, out=a.out, result=rep)
    cc = rep["rollup"]["control_check"]
    print(cc["line"])
    for c in cc["controls"]:
        print(f"\n{c['job']}  {c['organism']}: {c['verdict']}")
        for ch in (x for x in cc["checks"] if x["job"] == c["job"]):
            if ch["result"] == "PASS" and not a.all:
                continue
            obs = f"  got {ch['observed']}" if ch["observed"] != "" else ""
            exp = f"  want {ch['expected']}" if ch["expected"] else ""
            det = f"  ({ch['detail']})" if ch["detail"] else ""
            print(f"  {ch['result']:<7} {ch['check']}{exp}{obs}{det}")
    print(f"\nreport: {out / 'pilot_report.html'}  every check: {out / 'controls_check.tsv'}")
    return {"PASS": 0, "WARN": 0, "FAIL": 1, "NO_CONTROLS": 5}.get(cc["verdict"], 3)


def cmd_sightings(cfg: Config, a) -> int:
    """Write the sightings log of finished jobs from their archived results (jobs archived before
    the log existed, or again with --redo), then gather pilot_sightings.tsv."""
    from .sightings import write_all, write_job
    jobs, sel = _jobs(cfg, a)
    out = a.out or cfg.raw["report"]["out"]
    out_dir = Path(os.path.expandvars(os.path.expanduser(str(out)))) if out else cfg.data / "report"
    done = 0
    for job in sel:
        arch = cfg.results_dir / job.name
        if not (arch / "bins").is_dir():
            continue
        if (arch / "sightings" / "sightings.tsv").is_file() and not a.redo:
            continue
        n = write_job(job, arch / "bins", arch / "qc", arch / "sightings", {**cfg.raw["sightings"], "enabled": True})
        if n is not None:
            done += 1
            print(f"{job.name}: {n} sightings")
    path = write_all(cfg.results_dir, sel, out_dir)
    print(f"{done} job(s) logged; all sightings: {path}")
    return 0


def cmd_ani(cfg: Config, a) -> int:
    """Run the genome ANI check on finished jobs' archived bins (for jobs that finished
    before [ani] db was set, or again after the catalog grew with --redo)."""
    if not cfg.raw["ani"]["db"]:
        print("set [ani] db in the config first (see genome_ani/README.md)", file=sys.stderr)
        return 2
    jobs, sel = _jobs(cfg, a)
    store = StateStore(cfg.state_dir)
    cfg.data.mkdir(parents=True, exist_ok=True)
    lock, why = acquire_batch_lock(cfg)
    if lock is None:
        # it would compete for the CPU and could hold files open that the runner moves
        print(f"the runner is working right now ({why}); new jobs get the check in their place step. "
              "Run this when the runner has stopped (STOP file or Ctrl+C)", file=sys.stderr)
        return 3
    try:
        return _backfill_ani(cfg, a, jobs, sel, store)
    finally:
        lock.release()


def cmd_import_graphs(cfg: Config, a) -> int:
    """Take graphs exported by `run --until assemble` on another machine."""
    from .transfer import ImportProblem, find_exports, import_graph
    src = Path(a.src)
    found = find_exports(src)
    if not found:
        print(f"no exported graphs (<job>/graph.json) under {src}", file=sys.stderr)
        return 2
    jobs, sel = _jobs(cfg, a)
    by_name = {j.name: j for j in sel}
    unknown = sorted(set(found) - {j.name for j in jobs})
    store = StateStore(cfg.state_dir)
    cfg.data.mkdir(parents=True, exist_ok=True)
    lock, why = acquire_batch_lock(cfg)
    if lock is None:
        print(f"the runner is working right now ({why}); stop it first (STOP file or Ctrl+C)", file=sys.stderr)
        return 3
    imported = skipped = bad = 0
    try:
        for name, folder in found.items():
            if name not in by_name:
                if name in unknown:
                    print(f"{name}: not in the shortlist or co-assembly sets; left alone")
                    bad += 1
                continue
            try:
                res = import_graph(cfg, store, by_name[name], folder, force=a.force)
            except ImportProblem as exc:
                print(f"{name}: NOT imported: {exc}")
                bad += 1
                continue
            except OSError as exc:
                print(f"{name}: NOT imported: {exc}")
                bad += 1
                continue
            print(f"{name}: {res}")
            if res == "imported":
                imported += 1
            else:
                skipped += 1
    finally:
        lock.release()
    write_summary(cfg, jobs, store, refresh_report=False)
    print(f"{imported} imported, {skipped} skipped, {bad} not imported. "
          f"`run` now starts the imported jobs at binning.")
    return 1 if bad else 0


def _backfill_ani(cfg: Config, a, jobs, sel, store) -> int:
    env = dict(os.environ)
    env.update(cfg.env_for("place"))

    def run(cmd):
        r = subprocess.run(cmd, env=env, capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(((r.stderr or r.stdout).strip().splitlines() or [f"exit code {r.returncode}"])[-1])

    done = failed = skipped = not_ready = 0
    for j in sel:
        st = store.load(j.name)
        res = cfg.results_dir / j.name
        qc = res / "qc" / "euk_qc"
        if st["status"] != "done" or not (qc / "summary.tsv").is_file():
            not_ready += 1
            continue
        if (res / "ani" / "ani.tsv").is_file() and not a.redo:
            skipped += 1
            continue
        tmp = res / "ani.partial"
        if tmp.exists():
            shutil.rmtree(tmp)
        try:
            r = run_ani(cfg, j.name, qc, res / "bins" / "kept_bins", tmp, run, cfg.run["threads"])
        except Exception as exc:
            failed += 1
            print(f"{j.name}: FAILED: {exc}")
            shutil.rmtree(tmp, ignore_errors=True)
            continue
        if (res / "ani").exists():
            shutil.rmtree(res / "ani")
        if tmp.exists():
            tmp.rename(res / "ani")
        done += 1
        print(f"{j.name}: {r.get('ani_bins', 0)} bins " + ", ".join(f"{v} {k}" for k, v in
                                                               sorted((r.get('ani_calls') or {}).items())))
    print(f"{done} jobs checked, {skipped} already had a result (--redo to run again), {failed} failed, "
          f"{not_ready} not finished (or no QC result)")
    if done:
        out = write_report(cfg, jobs, store)
        print(f"report: {out / 'pilot_report.html'}")
    return 1 if failed else 0


def cmd_autostart(cfg: Config, a) -> int:
    py = cfg.tool("python")
    cfgp = Path(cfg.source).resolve() if cfg.source else Path("pilot.toml")
    action = subprocess.list2cmdline([py, "-m", "pilot_runner", "run", "--config", str(cfgp)])
    print("To start the runner again automatically after a restart (for example a Windows Update),")
    print("run this once in a Command Prompt. It creates a Task Scheduler task that starts the")
    print("runner when you log on. The runner skips finished work, so starting it twice is harmless:")
    print("the second copy sees the lock and exits.\n")
    print(f'schtasks /Create /TN "Algae pilot runner" /SC ONLOGON /RL LIMITED /TR "{action.replace(chr(34), chr(92) + chr(34))}"')
    print('\nTo remove it later:  schtasks /Delete /TN "Algae pilot runner" /F')
    print("If PYTHONPATH or other variables are needed, put them in [env] in the config, not the task.")
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="pilot_runner", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"pilot_runner {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p, selection=True):
        p.add_argument("--config", required=True, help="the TOML settings file")
        p.add_argument("-v", "--verbose", action="store_true")
        if selection:
            p.add_argument("--only", nargs="*", help="run only these jobs (accessions or co_<name>)")
            p.add_argument("--slice", nargs="*", help="only these shortlist slices, e.g. A E or A_coverage_ready")
            p.add_argument("--limit", type=int, help="only the first N selected jobs")
            p.add_argument("--no-coassembly", action="store_true", help="leave out co-assembly sets")

    common(sub.add_parser("check", help="check tools, folders, disks and network"))
    common(sub.add_parser("plan", help="list jobs and show the commands"))
    p = sub.add_parser("run", help="run or resume")
    common(p)
    p.add_argument("--retry-failed", action="store_true", help="give failed jobs another go from the failed step")
    p.add_argument("--until", choices=["assemble", "fetch"],
                   help="assemble: stop each job after assembly and export its graph (for a cloud machine). "
                        "fetch: with --worker, download the reads and stop")
    p.add_argument("--worker", action="store_true",
                   help="run exactly one job (--only JOB) beside other workers on the same data folder; "
                        "started by the supervisor, see README")
    p.add_argument("--export", help="with --until assemble: folder for the graphs (default <data>/graphs)")
    p = sub.add_parser("status", help="where every job stands")
    common(p)
    p.add_argument("--all", action="store_true", help="also list jobs not started")
    p = sub.add_parser("reset", help="redo a job from a step, or skip it")
    common(p, selection=False)
    p.add_argument("jobs", nargs="+")
    p.add_argument("--from", dest="step", choices=STAGES, default="fetch")
    p.add_argument("--skip", action="store_true", help="mark the job skipped instead")
    p = sub.add_parser("report", help="per-bin and per-sample results, and the roll-up")
    common(p)
    p.add_argument("--thresholds", help="novelty thresholds JSON (overrides [report] novelty_thresholds)")
    p.add_argument("--out", help="folder for the report (default [report] out, or <data>/report)")
    p = sub.add_parser("controls", help="pass/fail for the positive controls (slice E)")
    common(p)
    p.add_argument("--thresholds", help="novelty thresholds JSON (overrides [report] novelty_thresholds)")
    p.add_argument("--out", help="folder for the report (default [report] out, or <data>/report)")
    p.add_argument("--all", action="store_true", help="list passed checks too")
    p = sub.add_parser("ani", help="genome ANI check for finished jobs that do not have one yet")
    common(p)
    p.add_argument("--redo", action="store_true", help="run it again for jobs that already have a result")
    p = sub.add_parser("sightings", help="log what finished jobs saw but could not finish (out-of-scope finds)")
    common(p)
    p.add_argument("--redo", action="store_true", help="write the log again for jobs that already have one")
    p.add_argument("--out", help="folder for pilot_sightings.tsv (default [report] out, or <data>/report)")
    common(sub.add_parser("autostart", help="print the Task Scheduler command"), selection=False)
    p = sub.add_parser("import-graphs", help="take graphs assembled on another machine; jobs start at binning")
    common(p)
    p.add_argument("--from", dest="src", required=True, help="folder holding <job>/graph.json and <job>/graph")
    p.add_argument("--force", action="store_true",
                   help="replace a graph already made here, or take one made under another read cap")
    return ap


def main(argv: list[str] | None = None) -> int:
    a = build_parser().parse_args(argv)
    try:
        cfg = load_config(a.config)
    except (ConfigError, OSError) as exc:
        print(f"config error: {exc}", file=sys.stderr)
        return 2
    worker = a.cmd == "run" and a.worker
    if worker and (not a.only or len(a.only) != 1 or a.slice or a.limit or a.export):
        print("--worker takes exactly one job: --worker --only JOB (no --slice, --limit or --export)",
              file=sys.stderr)
        return 2
    if a.cmd == "run" and a.until == "fetch" and not worker:
        print("--until fetch is for a worker: add --worker --only JOB", file=sys.stderr)
        return 2
    try:
        if a.cmd == "run":
            jobs, sel = _jobs(cfg, a)
            if worker and len(sel) != 1:
                print(f"--worker: {a.only[0]} is not a job in the shortlist or co-assembly sets", file=sys.stderr)
                return 2
            setup_logging(cfg, a.verbose, worker_job=sel[0].name if worker else None)
            return Runner(cfg, sel, retry_failed=a.retry_failed, all_jobs=jobs,
                          until=a.until, export=a.export, worker=worker).run()
        setup_logging(None, a.verbose)
        return {"check": cmd_check, "plan": cmd_plan, "status": cmd_status, "reset": cmd_reset,
                "report": cmd_report, "controls": cmd_controls, "ani": cmd_ani, "sightings": cmd_sightings,
                "autostart": cmd_autostart, "import-graphs": cmd_import_graphs}[a.cmd](cfg, a)
    except ConfigError as exc:
        print(f"config error: {exc}", file=sys.stderr)
        return 2
