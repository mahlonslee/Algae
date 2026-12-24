"""The six steps of one job.

Each step writes into a fresh '<step>.partial' folder and returns a small dict of
facts for the state file. The runner renames the folder to '<step>' only when the step
returns normally, so a folder without '.partial' is always complete. A step that is
interrupted is simply run again from an empty folder.
"""

from __future__ import annotations

import fnmatch
import gzip
import json
import logging
import math
import os
import shutil
import threading
import time
from dataclasses import dataclass
from pathlib import Path

from . import ramcap
from .config import Config, trim_mode
from .sightings import write_job as write_sightings
from .jobs import Job, Run, host_names
from .results import LINKED_18S_SUFFIX
from .system import (RunResult, Stopped, available_ram_gb, free_gb, network_up, remove_tree,
                     run_tool)

log = logging.getLogger("pilot_runner")

FASTA_SUFFIXES = (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz")


class StageError(Exception):
    """A step failed in a way that retrying straight away will not fix."""


class NotEnoughDisk(StageError):
    pass


@dataclass
class Context:
    cfg: Config
    job: Job
    stop_now: threading.Event          # Ctrl+C: kill the running tool
    stop_after: threading.Event        # STOP file: finish the current step, then exit
    reclaim: object = None             # callable freeing failed jobs' scratch; True if it freed any

    @property
    def job_dir(self) -> Path:
        return self.cfg.work / self.job.name

    def stage_dir(self, stage: str) -> Path:
        if stage == "archive":
            return self.cfg.results_dir / self.job.name
        return self.job_dir / stage

    def log_path(self, stage: str) -> Path:
        return self.cfg.logs_dir / self.job.name / f"{stage}.log"

    @property
    def threads(self) -> int:
        return int(self.cfg.run["threads"])

    def run(self, stage: str, cmd: list[str], *, stdout_path: Path | None = None,
            cwd: Path | None = None, timeout_s: float | None = None, monitor=None,
            memory_limit_gb: float | None = None) -> RunResult:
        if self.stop_now.is_set():
            raise Stopped()
        res = run_tool(cmd, self.log_path(stage), env=self.cfg.env_for(stage), cwd=cwd,
                       timeout_s=timeout_s if timeout_s is not None else self.cfg.timeout_s(stage),
                       stop_event=self.stop_now, stdout_path=stdout_path, monitor=monitor,
                       memory_limit_gb=memory_limit_gb)
        if res.stopped:
            raise Stopped()
        return res

    def check(self, stage: str, res: RunResult, what: str) -> None:
        if res.timed_out:
            raise StageError(f"{what} timed out after {res.seconds / 3600:.1f} h; see {self.log_path(stage)}")
        if res.returncode != 0:
            raise StageError(f"{what} exited with code {res.returncode}: {log_tail(self.log_path(stage))}")

    def sleep(self, seconds: float) -> None:
        """Sleep, waking early if asked to stop."""
        if self.stop_now.wait(seconds):
            raise Stopped()


def log_tail(path: Path, lines: int = 3) -> str:
    try:
        text = path.read_text(encoding="utf-8", errors="replace").strip().splitlines()
    except OSError:
        return "(no log)"
    # The log is appended to on every attempt: only look at the output of the last command.
    last = max((i for i, l in enumerate(text) if l.startswith("$ ")), default=-1)
    tail = [l for l in text[last + 1:] if l.strip() and not l.startswith("[exit ")][-lines:]
    return " | ".join(t.strip()[:300] for t in tail) or "(empty log)"


def fasta_bp(path: Path) -> int:
    opener = gzip.open if path.name.endswith(".gz") else open
    bp = 0
    with opener(path, "rt", encoding="ascii", errors="replace") as fh:
        for line in fh:
            if not line.startswith(">"):
                bp += len(line.strip())
    return bp


def list_fasta(folder: Path) -> list[Path]:
    if not folder.is_dir():
        return []
    return sorted(p for p in folder.iterdir() if p.is_file() and p.name.endswith(FASTA_SUFFIXES))


def bin_name(path: Path) -> str:
    for suf in sorted(FASTA_SUFFIXES, key=len, reverse=True):
        if path.name.endswith(suf):
            return path.name[: -len(suf)]
    return path.stem


# =========================================================================== fetch

def _net_run(ctx: Context, cmd: list[str], what: str, *, stdout_path: Path | None = None,
             cleanup=None) -> RunResult:
    """Run a download command, waiting out network drops and retrying other failures."""
    net = ctx.cfg.raw["network"]
    failures = 0
    while True:
        if ctx.stop_now.is_set():
            raise Stopped()
        res = ctx.run("fetch", cmd, stdout_path=stdout_path)
        if res.returncode == 0 and not res.timed_out:
            return res
        if cleanup:
            cleanup()
        if not network_up(net["check_hosts"]):
            _wait_for_network(ctx, what)
            continue  # an outage does not count as a failure
        failures += 1
        if failures > int(net["retries"]):
            ctx.check("fetch", res, what)
            raise StageError(f"{what} failed {failures} times")
        wait = float(net["backoff_s"]) * failures
        log.warning("%s: %s failed (attempt %d), retrying in %.0f s", ctx.job.name, what, failures, wait)
        ctx.sleep(wait)


def _wait_for_network(ctx: Context, what: str) -> None:
    net = ctx.cfg.raw["network"]
    deadline = time.monotonic() + float(net["offline_wait_hours"]) * 3600
    log.warning("%s: network is down during %s; waiting for it to come back", ctx.job.name, what)
    while not network_up(net["check_hosts"]):
        if time.monotonic() > deadline:
            raise StageError(f"network down for more than {net['offline_wait_hours']} h during {what}")
        ctx.sleep(float(net["poll_s"]))
    log.info("%s: network is back", ctx.job.name)


def _need_disk(path: Path, need_gb: float, keep_free_gb: float, what: str,
               ctx: "Context | None" = None) -> None:
    """Check free space; with a context, wait for space to free up before giving up."""
    deadline = time.monotonic() + (float(ctx.cfg.run["disk_wait_hours"]) * 3600 if ctx else 0)
    warned = False
    while True:
        have = free_gb(path)
        if have >= need_gb + keep_free_gb:
            return
        if ctx is not None and ctx.reclaim is not None and _same_disk(path, ctx.cfg.work) and ctx.reclaim():
            continue
        if ctx is None or time.monotonic() >= deadline:
            raise NotEnoughDisk(f"not enough space for {what} on {path}: {have:.0f} GB free, "
                                f"need {need_gb:.0f} GB plus {keep_free_gb:.0f} GB kept free")
        if not warned:
            log.warning("%s: waiting for disk space on %s (%.0f GB free, need %.0f)",
                        ctx.job.name, path, have, need_gb + keep_free_gb)
            warned = True
        ctx.sleep(min(300.0, max(1.0, deadline - time.monotonic())))


def _same_disk(a: Path, b: Path) -> bool:
    def anchor(p):
        p = Path(p).resolve()
        while not p.exists() and p.parent != p:
            p = p.parent
        return p.stat().st_dev
    try:
        return anchor(a) == anchor(b)
    except OSError:
        return False


def fetch_mode(cfg: Config, run: Run, *, alone: bool = False) -> str:
    """How a run's reads are fetched. `alone`: the run is its job's only run."""
    if run.gbp_total is not None and run.gbp_total <= run.cap_gbp * float(cfg.run["stream_above_cap_factor"]):
        return "prefetch"
    if alone and run.gbp_total is not None and _find_sra(cfg, run.acc) is not None:
        # Already downloaded whole (an earlier attempt at a higher cap): convert the cached
        # file again, do not fetch the run a second time. --max-bases still holds the cap.
        # Not in a co-assembly, where each run must be cut to its share of the cap.
        return "prefetch"
    return "stream"


def fetch_estimate_gb(cfg: Config, job: Job) -> float:
    """Scratch space the FASTQ of this job will take."""
    gb = 0.0
    for r in job.runs:
        if r.gbp_total is not None and fetch_mode(cfg, r, alone=len(job.runs) == 1) == "prefetch":
            gbp = r.gbp_total           # fasterq-dump converts the whole run (up to 1.15 x cap)
        else:
            gbp = r.cap_gbp
        gb += gbp * float(cfg.run["fastq_gb_per_gbp"])
    return gb


def _find_sra(cfg: Config, acc: str) -> Path | None:
    for cand in (cfg.sra_cache / acc / f"{acc}.sra", cfg.sra_cache / acc / f"{acc}.sralite",
                 cfg.sra_cache / f"{acc}.sra", cfg.sra_cache / f"{acc}.sralite"):
        if cand.is_file() and cand.stat().st_size > 0:
            return cand
    return None


def _probe_bases_per_spot(ctx: Context, run: Run, out: Path) -> float:
    probe = out / f"{run.acc}.probe.fastq"
    spots = 2000
    _net_run(ctx, ctx.cfg.command("probe", acc=run.acc, probe_spots=spots), f"probing {run.acc}",
             stdout_path=probe)
    # Count bases per *spot*: -X counts spots. If the template splits mates into separate
    # records they share a name (@ACC.N), so spots are counted by distinct names.
    spot_ids: set[str] = set()
    bases = 0
    with open(probe, encoding="ascii", errors="replace") as fh:
        while True:
            head = fh.readline()
            if not head:
                break
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            if head.startswith("@"):
                name = head[1:].split()[0] if head[1:].split() else head
                spot_ids.add(name.rsplit("/", 1)[0])
                bases += len(seq)
    probe.unlink()
    n = len(spot_ids)
    if n == 0:
        raise StageError(f"{run.acc}: probe returned no reads (does the accession exist?)")
    return bases / n


def _collect_fastq(folder: Path, run: Run) -> dict:
    r1, r2, single = (folder / f"{run.acc}_1.fastq", folder / f"{run.acc}_2.fastq",
                      folder / f"{run.acc}.fastq")
    if r1.is_file() and r2.is_file() and r1.stat().st_size and r2.stat().st_size:
        if single.exists():  # unpaired leftovers from --split-3; not used by the assembler
            single.unlink()
        return {"r1": r1.name, "r2": r2.name, "bytes": r1.stat().st_size + r2.stat().st_size}
    if single.is_file() and single.stat().st_size:
        return {"single": single.name, "bytes": single.stat().st_size}
    raise StageError(f"{run.acc}: no FASTQ produced in {folder}")


def stage_fetch(ctx: Context, out: Path, *, ahead_of_other_job: bool = False) -> dict:
    cfg = ctx.cfg
    r = cfg.run
    keep_free = float(r["min_free_work_gb"]) + (float(r["assembly_scratch_gb"]) if ahead_of_other_job else 0)
    # Running ahead, a shortage is not waited out here: the runner defers the download instead.
    _need_disk(cfg.work, fetch_estimate_gb(cfg, ctx.job), keep_free, f"the reads of {ctx.job.name}",
               None if ahead_of_other_job else ctx)
    tmp = ctx.job_dir / "tmp"
    runs_out = []
    for run in ctx.job.runs:
        mode = fetch_mode(cfg, run, alone=len(ctx.job.runs) == 1)
        info = {"acc": run.acc, "mode": mode, "cap_gbp": run.cap_gbp, "gbp_total": run.gbp_total}
        if mode == "prefetch":
            sra = _find_sra(cfg, run.acc)
            if sra is None:
                _need_disk(cfg.sra_cache, run.gbp_total * float(r["sra_gb_per_gbp"]),
                           float(r["min_free_data_gb"]), f"{run.acc}.sra",
                           None if ahead_of_other_job else ctx)
                cfg.sra_cache.mkdir(parents=True, exist_ok=True)
                _net_run(ctx, cfg.command("prefetch", acc=run.acc, sra_dir=cfg.sra_cache),
                         f"downloading {run.acc}")
                sra = _find_sra(cfg, run.acc)
                if sra is None:
                    raise StageError(f"prefetch finished but no {run.acc}.sra found under {cfg.sra_cache}")
            remove_tree(tmp)
            tmp.mkdir(parents=True)
            res = ctx.run("fetch", cfg.command("fasterq_dump", sra_file=sra, out=out, tmp=tmp,
                                               fetch_threads=min(ctx.threads, 8), acc=run.acc))
            ctx.check("fetch", res, f"fasterq-dump {run.acc}")
            remove_tree(tmp)
            if not r["keep_sra"]:
                remove_tree(sra.parent if sra.parent.name == run.acc else sra)
        else:
            bps = _probe_bases_per_spot(ctx, run, out)
            max_spots = max(1, math.ceil(run.cap_gbp * 1e9 / bps))
            info.update(bases_per_spot=round(bps, 1), max_spots=max_spots)

            def clean(acc=run.acc):
                for name in (f"{acc}.fastq", f"{acc}_1.fastq", f"{acc}_2.fastq"):
                    (out / name).unlink(missing_ok=True)
            _net_run(ctx, cfg.command("stream", acc=run.acc, max_spots=max_spots, out=out),
                     f"streaming {run.acc}", cleanup=clean)
        info.update(_collect_fastq(out, run))
        trim = trim_mode(r, ctx.job.name)
        if trim == "auto":
            info.update(_adapter_check(ctx, out, run, info))
            trim = info.get("adapter_check") == "trim"
        if trim:
            info.update(_trim_adapters(ctx, out, run, info))
        runs_out.append(info)
    (out / "reads.json").write_text(json.dumps({"runs": runs_out}, indent=1), encoding="utf-8")
    return {"runs": runs_out, "fastq_gb": round(sum(x["bytes"] for x in runs_out) / 1e9, 2)}


def _trim_adapters(ctx: Context, out: Path, run: Run, info: dict) -> dict:
    """Trim adapters from one paired run with fastp ([run] adapter_trim). The trimmed files take
    the raw files' names, so the assembler and every later step read them as before. Single-end
    runs are left as they are. Returns the facts kept in reads.json and the state file."""
    if "r1" not in info:
        log.info("%s: single-end run, not trimmed", run.acc)
        return {"trim": "skipped (single-end)"}
    r1, r2 = out / info["r1"], out / info["r2"]
    o1, o2 = out / f"{run.acc}_1.trim.fastq", out / f"{run.acc}_2.trim.fastq"
    report = out / f"{run.acc}.fastp.json"
    for p in (o1, o2):
        p.unlink(missing_ok=True)
    res = ctx.run("fetch", ctx.cfg.command("trim", r1=r1, r2=r2, o1=o1, o2=o2, json=report,
                                           html=out / f"{run.acc}.fastp.html",
                                           trim_threads=min(ctx.threads, 8), acc=run.acc))
    ctx.check("fetch", res, f"adapter trimming {run.acc}")
    if not (o1.is_file() and o2.is_file() and o1.stat().st_size and o2.stat().st_size):
        raise StageError(f"{run.acc}: adapter trimming wrote no reads")
    from .system import _replace_retry
    _replace_retry(o1, r1)      # just written: on Windows a virus scan can hold them for a moment
    _replace_retry(o2, r2)
    facts = {"trim": "done", "bytes": r1.stat().st_size + r2.stat().st_size}
    try:
        facts.update(trim_report_facts(json.loads(report.read_text(encoding="utf-8"))))
    except (OSError, ValueError, KeyError, TypeError) as e:
        log.warning("%s: could not read the trimming report %s (%s)", run.acc, report, e)
    return facts


def _head_fastq(src: Path, dst: Path, reads: int) -> int:
    """Copy the first `reads` records of a FASTQ (4 lines each). Returns the records copied."""
    n = 0
    with open(src, "rb") as fi, open(dst, "wb") as fo:
        for i, line in enumerate(fi):
            if i >= 4 * reads:
                break
            fo.write(line)
            n = i
    return (n + 1) // 4


def _adapter_check(ctx: Context, out: Path, run: Run, info: dict) -> dict:
    """[run] adapter_trim = "auto": trim the first adapter_check_pairs pairs with commands.trim
    and decide from the share of bases it removes. The sample files are deleted; the report is
    kept as <acc>.adapter_check.json."""
    if "r1" not in info:
        return {"adapter_check": "skipped (single-end)"}
    r = ctx.cfg.run
    pairs, cut = int(r["adapter_check_pairs"]), float(r["adapter_trim_min_pct"])
    tmp = out / "adapter_check"
    tmp.mkdir(exist_ok=True)
    try:
        s1, s2, o1, o2 = (tmp / f"{run.acc}_{x}.fastq" for x in ("1", "2", "1.trim", "2.trim"))
        got = min(_head_fastq(out / info["r1"], s1, pairs), _head_fastq(out / info["r2"], s2, pairs))
        report = out / f"{run.acc}.adapter_check.json"
        res = ctx.run("fetch", ctx.cfg.command("trim", r1=s1, r2=s2, o1=o1, o2=o2, json=report,
                                               html=tmp / f"{run.acc}.check.html",
                                               trim_threads=min(ctx.threads, 8), acc=run.acc))
        ctx.check("fetch", res, f"adapter check {run.acc}")
        facts = trim_report_facts(json.loads(report.read_text(encoding="utf-8")))
    finally:
        remove_tree(tmp)
    before = facts["trim_bases_before"]
    pct = round(100.0 * (before - facts["trim_bases_after"]) / before, 2) if before else 0.0
    decision = "trim" if pct >= cut else "no trim"
    log.info("%s: adapter check on %d pairs: %.1f%% of bases removed (cut-off %.1f%%): %s",
             run.acc, got, pct, cut, decision)
    return {"adapter_check": decision, "adapter_check_pairs": got, "adapter_check_pct": pct,
            "adapter_check_cutoff_pct": cut}


def trim_report_facts(rep: dict) -> dict:
    """Facts from a fastp (-j) or cutadapt (--json) report of a paired run."""
    if "adapter_cutting" in rep:                                  # fastp
        before, after = rep["summary"]["before_filtering"], rep["summary"]["after_filtering"]
        return {"trim": "fastp",
                "trim_reads_with_adapter": int(rep["adapter_cutting"]["adapter_trimmed_reads"]),
                "trim_adapter_bases": int(rep["adapter_cutting"]["adapter_trimmed_bases"]),
                "trim_bases_before": int(before["total_bases"]),
                "trim_bases_after": int(after["total_bases"]),
                "trim_reads_dropped": int(before["total_reads"]) - int(after["total_reads"])}
    if rep.get("tag") == "Cutadapt report" or "read_counts" in rep:  # cutadapt
        rc, bc = rep["read_counts"], rep["basepair_counts"]
        return {"trim": "cutadapt",
                "trim_reads_with_adapter": int(rc["read1_with_adapter"] or 0) + int(rc["read2_with_adapter"] or 0),
                # bases lost to adapters and the length filter; cutadapt does not count them apart
                "trim_adapter_bases": int(bc["input"]) - int(bc["output"]),
                "trim_bases_before": int(bc["input"]),
                "trim_bases_after": int(bc["output"]),
                "trim_reads_dropped": 2 * (int(rc["input"]) - int(rc["output"]))}
    raise KeyError("neither a fastp nor a cutadapt report")


def read_fetch(ctx: Context) -> list[dict]:
    d = ctx.stage_dir("fetch")
    return json.loads((d / "reads.json").read_text(encoding="utf-8"))["runs"]


# =========================================================================== assemble

def wait_for_ram(ctx: Context) -> None:
    need = float(ctx.cfg.run["max_ram_gb"]) + 2
    deadline = time.monotonic() + float(ctx.cfg.run["ram_wait_minutes"]) * 60
    warned = False
    while True:
        have = available_ram_gb()
        if have is None or have >= need:
            return
        if time.monotonic() > deadline:
            log.warning("%s: only %.0f GB RAM free (want %.0f); starting the assembly anyway",
                        ctx.job.name, have, need)
            return
        if not warned:
            log.warning("%s: only %.0f GB RAM free, want %.0f; waiting up to %s min (close other programs)",
                        ctx.job.name, have, need, ctx.cfg.run["ram_wait_minutes"])
            warned = True
        ctx.sleep(30)


def stage_assemble(ctx: Context, out: Path) -> dict:
    cfg = ctx.cfg
    _need_disk(cfg.work, float(cfg.run["assembly_scratch_gb"]), float(cfg.run["min_free_work_gb"]),
               f"assembling {ctx.job.name}", ctx)
    fetch = ctx.stage_dir("fetch")
    runs = read_fetch(ctx)
    pairs = ";".join(f"{fetch / x['r1']},{fetch / x['r2']}" for x in runs if "r1" in x)
    singles = ";".join(str(fetch / x["single"]) for x in runs if "single" in x)
    if singles and (pairs or not cfg.has_command("assemble_single")):
        raise StageError("single-end reads need commands.assemble_single (and cannot be mixed with paired runs)")
    max_ram = float(cfg.run["max_ram_gb"])
    target = max_ram * float(cfg.run["ram_target_fraction"])

    # bm-graph applies --max-bases to each read set it loads (io.rs load_pair_ex), not to the job.
    # A co-assembly's cap is shared equally between its runs (as the download already is), so
    # each run gets its share: a cap lowered after a memory failure then lowers what is loaded.
    n_sets = max(1, len(runs))

    def command(cap_gbp: float) -> list[str]:
        # {job} lets a wrapper such as resman name each lane's assembly after its job
        values = dict(job=ctx.job.name, out=out, threads=ctx.threads, pairs=pairs, singles=singles, reads_dir=fetch,
                      max_bases=int(round(cap_gbp * 1e9 / n_sets)), max_ram_gb=cfg.run["max_ram_gb"],
                      ram_target_gb=f"{target:.1f}")
        return cfg.command("assemble_single" if singles else "assemble", **values)

    own = _job_cap_facts(ctx, runs)
    wait_for_ram(ctx)
    if not cfg.run["ram_guard"] or max_ram <= 0:
        res = ctx.run("assemble", command(ctx.job.cap_gbp))
        ctx.check("assemble", res, "assembly")
        if not any(out.iterdir()):
            raise StageError("the assembler finished but wrote nothing")
        facts = {"seconds": round(res.seconds), "peak_ram_gb": _r(res.peak_ram_gb)}
        if own:     # no memory guard to report the cap: report the job's own
            facts.update(read_cap_gbp=round(ctx.job.cap_gbp, 2), **own)
        return facts
    return {**_assemble_capped(ctx, out, command, max_ram, target), **own}


def _job_cap_facts(ctx: Context, runs: list[dict]) -> dict:
    """Facts about a job whose read cap is its own (readcap.py), and a warning when the reads
    on disk were downloaded for a lower cap than the job has now."""
    job = ctx.job
    source = job.info.get("cap_source") or "global"
    fetched = sum(float(x.get("cap_gbp") or 0) for x in runs)
    if 0 < fetched < job.cap_gbp - 1e-6 and any(x.get("mode") == "stream" for x in runs):
        log.warning("%s: the reads on disk were downloaded for a cap of %.2f Gbp and the job's cap is now "
                    "%.2f; to read more, run `reset --from fetch` for this job",
                    job.name, fetched, job.cap_gbp)
    if source == "global":
        return {}
    log.info("%s: read cap %.2f Gbp of %s (%s)", job.name, job.cap_gbp, ctx.cfg.run["cap_gbp"],
             job.info.get("cap_note") or source)
    return {"job_cap_source": source, "job_cap_note": job.info.get("cap_note") or ""}


def _assemble_capped(ctx: Context, out: Path, command, max_ram: float, target: float) -> dict:
    """Run bm-graph under the memory cap, lowering the read cap until it fits (see ramcap.py)."""
    cfg, r = ctx.cfg, ctx.cfg.run
    model = ramcap.model_from(r)
    min_cap = float(r["min_cap_gbp"])
    full_cap = ctx.job.cap_gbp
    cap, scale, why = full_cap, 1.0, ""
    probe_file = ramcap.probe_path(cfg.logs_dir, ctx.job.name)
    probe = ramcap.load_probe(probe_file)
    if probe:
        # The complexity is already known from an earlier attempt: start at the cap that fits.
        scale = max(1.0, float(probe.get("scale", 1.0)))
        # The count may come from another read cap than the job has now (readcap.py), so the
        # model looks for the largest cap up to the job's own, not up to the depth it was taken at.
        fit = model.cap_for(target, probe["solid_k19"], probe["at_gbp"], scale=scale, max_gbp=full_cap)
        if fit < cap:
            cap, why = max(fit, min(min_cap, full_cap)), "complexity known from an earlier attempt"
            log.info("%s: read cap %.2f Gbp (of %.2f), %s", ctx.job.name, cap, full_cap, why)
    attempts: list[dict] = []
    seconds = 0.0
    peak = None
    for i in range(int(r["ram_retries"]) + 1):
        for child in list(out.iterdir()):
            remove_tree(child) if child.is_dir() else child.unlink()
        log_path = ctx.log_path("assemble")
        log_path.parent.mkdir(parents=True, exist_ok=True)
        offset = log_path.stat().st_size if log_path.exists() else 0
        watch = ramcap.AssemblyWatch(log_path, offset, model, target, max_ram, cap, min(min_cap, cap), scale=scale)
        res = ctx.run("assemble", command(cap), monitor=watch,
                      memory_limit_gb=max_ram if r["ram_hard_limit"] else None)
        watch.finish()
        seconds += res.seconds
        if res.peak_ram_gb is not None:
            peak = max(peak or 0.0, res.peak_ram_gb)
        observed = max(watch.observed_gb, res.peak_ram_gb or 0.0)
        over = res.killed_reason == "over" or (
            res.returncode != 0 and not res.timed_out and
            (watch.oom_seen or observed >= 0.97 * max_ram))
        attempt = {"cap_gbp": round(cap, 2), "seconds": round(res.seconds), "peak_ram_gb": _r(res.peak_ram_gb),
                   "solid_k19": watch.solid, "predicted_gb": watch.predicted_gb,
                   "outcome": "ok" if res.returncode == 0 and not res.killed_reason else
                   ("complexity" if res.killed_reason == "complexity" else "over" if over else "failed")}
        attempts.append(attempt)
        if watch.solid:
            ramcap.save_probe(probe_file, {"solid_k19": watch.solid, "distinct_k19": watch.distinct,
                                           "at_gbp": round(watch.loaded_gbp or cap, 3), "scale": scale,
                                           "predicted_gb": watch.predicted_gb})
        if attempt["outcome"] in ("ok", "failed"):
            break
        # Too big: choose a lower read cap and assemble again from the same reads.
        if attempt["outcome"] == "over" and watch.solid and watch.predicted_gb:
            # Bigger than the model said: scale the model for this sample by what was seen. The run was stopped
            # at the cap, so what was seen is a lower bound on its peak: allow for ram_over_growth more
            # (SRR31784488, 12-17: over at 10 and again at 8.75 Gbp, then 45.7 GB at 7.75; this goes to 7.75 at once).
            seen = max(observed, max_ram) * float(r["ram_over_growth"])
            scale = max(scale * 1.1, scale * seen / watch.predicted_gb)
            ramcap.save_probe(probe_file, {"solid_k19": watch.solid, "distinct_k19": watch.distinct,
                                           "at_gbp": round(watch.loaded_gbp or cap, 3), "scale": round(scale, 3),
                                           "predicted_gb": watch.predicted_gb})
        if watch.solid:
            new = model.cap_for(target, watch.solid, watch.loaded_gbp or cap, scale=scale)
        else:
            new = cap * float(r["ram_backoff"])
        new = min(new, cap * 0.95)                  # always a real step down
        floor = min(min_cap, full_cap)
        if cap <= floor + 1e-9:
            raise StageError(f"the assembly needs more than {max_ram:.0f} GB even at the minimum read cap "
                             f"({cap:.2f} Gbp): {watch.detail or 'it ran out of memory'}")
        new = max(new, floor)
        log.warning("%s: assembly stopped (%s); assembling again at %.2f Gbp instead of %.2f",
                    ctx.job.name, watch.detail or f"over the {max_ram:.0f} GB cap", new, cap)
        cap, why = new, watch.detail or "over the memory cap"
    else:
        raise StageError(f"the assembly did not fit in {max_ram:.0f} GB after {len(attempts)} tries "
                         f"(last read cap {cap:.2f} Gbp)")
    last = attempts[-1]
    if last["outcome"] == "failed":
        ctx.check("assemble", res, "assembly")
    if not any(out.iterdir()):
        raise StageError("the assembler finished but wrote nothing")
    facts = {"seconds": round(seconds), "peak_ram_gb": _r(peak), "read_cap_gbp": round(cap, 2),
             "full_cap_gbp": round(full_cap, 2), "solid_k19": last["solid_k19"],
             "predicted_peak_gb": last["predicted_gb"]}
    if len(attempts) > 1 or cap < full_cap:
        facts.update(ram_attempts=attempts, cap_reason=why)
    return facts


def _r(x):
    return round(x, 2) if x is not None else None


# =========================================================================== bin

def stage_bin(ctx: Context, out: Path) -> dict:
    res = ctx.run("bin", ctx.cfg.command("bin", graph=ctx.stage_dir("assemble"), out=out,
                                         threads=ctx.threads))
    ctx.check("bin", res, "the solver")
    kept = out / "kept_bins"
    if not kept.is_dir():
        raise StageError(f"the solver finished but there is no {kept.name} folder")
    bins = list_fasta(kept)
    return {"bins": len(bins), "seconds": round(res.seconds), "peak_ram_gb": _r(res.peak_ram_gb)}


# =========================================================================== qc

def _is_circular(cfg: Config, p: Path) -> bool:
    return fnmatch.fnmatch(p.name, cfg.raw["place"]["circular_glob"])


def contig_depths(paths_tsv: Path, dst: Path) -> int:
    """contig <tab> depth from the solver's contigs.paths.tsv, for euk_qc --depth.

    Each row is `contig <tab> unitig{+|-}:length:depth:flag,...`. The contig's depth is
    the length-weighted mean depth of its unitigs, leaving out those flagged `S` (short
    shared unitigs, whose depth mixes the copies that share them) unless the contig has
    nothing else. The solver's contig names carry no depth, so without this table euk_qc
    has none: no nuclear_depth per bin, no 'deep' organelle rule, and the organelle track
    cannot compare an organelle with its nucleus. Returns the number of contigs written."""
    if not paths_tsv.is_file():
        return 0
    n = 0
    with open(paths_tsv, encoding="utf-8", newline="") as src, \
            open(dst, "w", encoding="utf-8", newline="\n") as out:
        out.write("contig\tdepth\n")
        for line in src:
            contig, _, path = line.rstrip("\r\n").partition("\t")
            sums = {True: [0.0, 0], False: [0.0, 0]}     # key: unitig flagged S
            for u in path.split(","):
                parts = u.split(":")
                if len(parts) < 4:
                    continue
                try:
                    length, depth = int(parts[1]), float(parts[2])
                except ValueError:
                    continue
                s = sums[parts[3] == "S"]
                s[0] += length * depth
                s[1] += length
            tot, bp = sums[False] if sums[False][1] else sums[True]
            if contig and bp:
                out.write(f"{contig}\t{tot / bp:.2f}\n")
                n += 1
    return n


def _qc_candidates(ctx: Context, out: Path) -> tuple[Path, list[str], Path, list[str]]:
    """Copy the nuclear-sized bins to out/bins and the organelle candidates to out/organelle_candidates."""
    cfg = ctx.cfg
    q = cfg.raw["qc"]
    kept = ctx.stage_dir("bin") / "kept_bins"
    min_bp = float(q["min_bin_mb"]) * 1e6
    org_min_bp = float(q["organelle_min_kb"]) * 1e3
    bins_dir = out / "bins"
    bins_dir.mkdir()
    org_dir = out / "organelle_candidates"
    candidates, organelle_files = [], []
    for p in list_fasta(kept):
        circ = _is_circular(cfg, p)
        bp = None if circ else fasta_bp(p)
        if not circ and bp >= min_bp:
            shutil.copy2(p, bins_dir / p.name)
            candidates.append(p.name)
        elif q["organelles"] and (circ or bp >= org_min_bp):
            org_dir.mkdir(exist_ok=True)
            shutil.copy2(p, org_dir / p.name)
            organelle_files.append(p.name)
    return bins_dir, candidates, org_dir, organelle_files


def _qc_host_screen(ctx: Context, out: Path, bins_dir: Path, candidates: list[str],
                    org_dir: Path, organelle_files: list[str], result: dict) -> list[str]:
    """host_filter screen of the candidates; returns the euk_qc arguments that pass it on."""
    cfg = ctx.cfg
    hosts = host_names(cfg, ctx.job)
    if not hosts:
        return []
    h = cfg.raw["host"]
    screen = out / "host_screen.tsv"
    dirs = [str(d) for d, names in ((bins_dir, candidates), (org_dir, organelle_files)) if names]
    cmd = ([cfg.tool("python"), "-m", "host_filter", "screen", "--contigs"] + dirs +
           ["--sketch"] + [str(h["sketches"][n]) for n in hosts]
           + ["--out", str(screen), "--threads", str(ctx.threads),
              "--min-containment", str(h["min_containment"]), "--min-hits", str(h["min_hits"])])
    res = ctx.run("qc", cmd)
    ctx.check("qc", res, "host_filter")
    _host_facts(screen, organelle_files, hosts, result)
    return _host_args(cfg, screen)


def _host_args(cfg: Config, screen: Path) -> list[str]:
    h = cfg.raw["host"]
    return ["--host-screen", str(screen), "--host-kmer-min-containment", str(h["min_containment"]),
            "--host-kmer-min-hits", str(h["min_hits"])]


def _host_facts(screen: Path, organelle_files: list[str], hosts: list[str], result: dict) -> None:
    result["host_genomes"] = hosts
    org_names = {bin_name(Path(n)) for n in organelle_files}
    host_rows = [r for r in read_tsv(screen) if r.get("call") == "host"
                 and r.get("bin") not in org_names]
    result["host_contigs"] = len(host_rows)
    result["host_mb"] = round(sum(int(r.get("length") or 0) for r in host_rows) / 1e6, 2)


def _qc_rrna_links(ctx: Context, out: Path, query: Path, bins_dir: Path) -> Path | None:
    """euk_qc link-rrna, which needs the assembly graph in scratch. The folder, or None."""
    cfg = ctx.cfg
    if not cfg.has_command("rrna_links"):
        return None
    graph = ctx.stage_dir("assemble")
    if not (graph / "unitig_graph.gfa").is_file():
        # a job redone from the archive has no graph (keep_graph = false)
        log.warning("%s: no assembly graph in scratch; rRNA arrays outside the bins "
                    "are not looked for", ctx.job.name)
        return None
    dst = out / "rrna_links.out"
    res = ctx.run("qc", cfg.command("rrna_links", query=query, out=dst, threads=ctx.threads,
                                    bins_dir=bins_dir, out_dir=out, graph=graph,
                                    solver_dir=ctx.stage_dir("bin")))
    ctx.check("qc", res, "rrna_links")
    if not dst.exists():
        raise StageError(f"commands.rrna_links must write its result to {{out}} ({dst})")
    return dst


def _write_query(out: Path, bins_dir: Path, candidates: list[str], org_dir: Path,
                 organelle_files: list[str]) -> Path:
    # One query for DIAMOND and Tiara: the nuclear candidates and the organelle candidates.
    # euk_qc reads only the hits of the contigs it is given, so each run sees its own.
    query = out / "candidates.fa"
    with open(query, "wb") as dst:
        for folder, names in ((bins_dir, candidates), (org_dir, organelle_files)):
            for name in names:
                src = folder / name
                opener = gzip.open if name.endswith(".gz") else open
                with opener(src, "rb") as fh:
                    shutil.copyfileobj(fh, dst)
                dst.write(b"\n")
    return query


def _markers_format(ctx: Context, out: Path) -> str:
    fmt = ctx.cfg.raw["qc"]["markers_format"]
    if fmt == "generic" and (out / "markers.out" / "lineages.tsv").is_file():
        # euk_qc scan-markers writes BUSCO-style tables; read as generic they would
        # silently score nothing (an older pilot.toml may still say generic).
        log.warning("%s: [qc] markers_format is 'generic' but the markers command is euk_qc "
                    "scan-markers; reading its tables as 'busco'", ctx.job.name)
        fmt = "busco"
    return fmt


def stage_qc(ctx: Context, out: Path) -> dict:
    """The eukaryote check of the nuclear-sized bins (euk_qc run), then the organelle track
    (euk_qc organelles): closed circles and the bins too small for the check are typed as
    plastid or mitochondrion and paired with a nuclear bin.

    With [qc] remote = true the PC does only the cheap steps that need its own files (host
    screen, rRNA links through the assembly graph, contig depths), writes a request package to
    [qc] remote_outbox and raises RemoteWait; a cloud session runs DIAMOND, the markers, the
    rRNA scan and both euk_qc runs, and its result package in [qc] remote_inbox is taken in
    the next time this step runs (remote_qc.py)."""
    cfg = ctx.cfg
    q = cfg.raw["qc"]
    bins_dir, candidates, org_dir, organelle_files = _qc_candidates(ctx, out)
    result = {"candidates": len(candidates), "tiers": {}, "pass": []}
    if organelle_files:
        result["organelle_candidates"] = len(organelle_files)
    if not candidates:
        log.info("%s: no bins of %.1f Mb or more; nothing for the eukaryote check", ctx.job.name, q["min_bin_mb"])
        if not organelle_files:
            return result
    if q["remote"]:
        return _stage_qc_remote(ctx, out, bins_dir, candidates, org_dir, organelle_files, result)

    query = _write_query(out, bins_dir, candidates, org_dir, organelle_files)
    args = _qc_host_screen(ctx, out, bins_dir, candidates, org_dir, organelle_files, result)
    evidence = []                       # what both euk_qc runs read
    if q["diamond_db"]:
        dtsv = out / "diamond.tsv"
        res = ctx.run("qc", cfg.command("diamond", query=query, diamond_db=q["diamond_db"], out=dtsv,
                                        threads=ctx.threads))
        ctx.check("qc", res, "DIAMOND")
        evidence += ["--diamond", str(dtsv)]
    else:
        log.warning("%s: no [qc] diamond_db set; host and contamination checks will be weak", ctx.job.name)
    if cfg.has_command("tiara"):
        dst = out / "tiara.out"
        res = ctx.run("qc", cfg.command("tiara", query=query, out=dst, threads=ctx.threads,
                                        bins_dir=bins_dir, out_dir=out))
        ctx.check("qc", res, "tiara")
        if not dst.exists():
            raise StageError(f"commands.tiara must write its result to {{out}} ({dst})")
        evidence += ["--tiara", str(dst)]
    for key, flag in (("taxdump", "--taxdump"), ("lineages", "--lineages"),
                      ("organelle_subjects", "--organelle-subjects"), ("euk_qc_config", "--config")):
        if q[key]:
            evidence += [flag, str(q[key])]
    evidence += args
    depth_tsv = out / "contig_depth.tsv"
    if contig_depths(ctx.stage_dir("bin") / "contigs.paths.tsv", depth_tsv):
        evidence += ["--depth", str(depth_tsv)]     # both euk_qc runs: nuclear and organelle depth
    else:
        log.warning("%s: no contig depths from the solver (contigs.paths.tsv); organelles can only be "
                    "paired by lineage", ctx.job.name)

    qc_out = out / "euk_qc"
    if candidates:
        args = list(evidence)
        graph = ctx.stage_dir("assemble")
        for name, flag in (("markers", "--markers"), ("rrna", "--rrna"), ("rrna_links", "--rrna-links"),
                           ("reference_markers", "--reference-markers"), ("eukcc", "--eukcc")):
            if not cfg.has_command(name):
                continue
            if name == "rrna_links":
                dst = _qc_rrna_links(ctx, out, query, bins_dir)
                if dst is None:
                    continue
            else:
                dst = out / f"{name}.out"
                res = ctx.run("qc", cfg.command(name, query=query, out=dst, threads=ctx.threads,
                                                bins_dir=bins_dir, out_dir=out, graph=graph,
                                                solver_dir=ctx.stage_dir("bin")))
                ctx.check("qc", res, name)
                if not dst.exists():
                    raise StageError(f"commands.{name} must write its result to {{out}} ({dst})")
            args += [flag, str(dst)]
        if cfg.has_command("markers"):
            args += ["--markers-format", _markers_format(ctx, out)]
            if q["marker_list"]:
                args += ["--marker-list", q["marker_list"]]
        if cfg.has_command("reference_markers"):
            args += ["--reference-markers-format", q["reference_markers_format"]]
        args += [str(a) for a in q["extra_args"]]
        cmd = [cfg.tool("python"), "-m", "euk_qc", "run", "--bins", str(bins_dir), "--out", str(qc_out)] + args
        res = ctx.run("qc", cmd)
        ctx.check("qc", res, "euk_qc")

    if organelle_files:
        org_out = out / "organelles"
        cmd = [cfg.tool("python"), "-m", "euk_qc", "organelles", "--seqs", str(org_dir), "--out", str(org_out),
               "--circular-glob", cfg.raw["place"]["circular_glob"]] + evidence
        if (qc_out / "summary.tsv").is_file():
            cmd += ["--bins-summary", str(qc_out / "summary.tsv")]
        res = ctx.run("qc", cmd)
        ctx.check("qc", res, "euk_qc organelles")
    query.unlink()  # a copy of the bins; no need to keep it
    return _qc_tally(cfg, out, candidates, organelle_files, result)


def _qc_tally(cfg: Config, out: Path, candidates: list[str], organelle_files: list[str], result: dict) -> dict:
    """The step's facts from euk_qc's summary.tsv and organelles.tsv."""
    q = cfg.raw["qc"]
    if candidates:
        rows = read_tsv(out / "euk_qc" / "summary.tsv")
        tiers: dict[str, int] = {}
        for row in rows:
            tiers[row.get("tier", "?")] = tiers.get(row.get("tier", "?"), 0) + 1
        passing = [row["bin"] for row in rows if row.get("tier") in q["place_tiers"]]
        result.update(tiers=tiers, **{"pass": passing})
    if organelle_files:
        org_rows = read_tsv(out / "organelles" / "organelles.tsv")
        counts: dict[str, int] = {}
        for r in org_rows:
            if r.get("category") in ORGANELLE_TYPES:
                counts[r["category"]] = counts.get(r["category"], 0) + 1
        result["organelles"] = counts
        result["organelles_paired"] = sum(1 for r in org_rows if r.get("paired_bin"))
    return result


def _stage_qc_remote(ctx: Context, out: Path, bins_dir: Path, candidates: list[str], org_dir: Path,
                     organelle_files: list[str], result: dict) -> dict:
    from . import remote_qc
    cfg = ctx.cfg
    hosts = host_names(cfg, ctx.job)
    got = remote_qc.take_result(cfg, ctx.job.name, out)
    if got is not None:
        if hosts:
            _host_facts(out / "host_screen.tsv", organelle_files, hosts, result)
        result["remote"] = got
        log.info("%s: cloud QC result %s taken in", ctx.job.name, got["request_id"])
        return _qc_tally(cfg, out, candidates, organelle_files, result)
    if remote_qc.request_pending(cfg, ctx.job.name):
        raise remote_qc.RemoteWait(f"waiting for the cloud QC result of request "
                                   f"{remote_qc.request_pending(cfg, ctx.job.name)}")
    # The PC's part: the steps that need its own files.
    query = _write_query(out, bins_dir, candidates, org_dir, organelle_files)
    _qc_host_screen(ctx, out, bins_dir, candidates, org_dir, organelle_files, result)
    has_depth = bool(contig_depths(ctx.stage_dir("bin") / "contigs.paths.tsv", out / "contig_depth.tsv"))
    if not has_depth:
        log.warning("%s: no contig depths from the solver (contigs.paths.tsv); organelles can only be "
                    "paired by lineage", ctx.job.name)
    links = _qc_rrna_links(ctx, out, query, bins_dir) if candidates else None
    query.unlink()
    rid = remote_qc.write_request(cfg, ctx.job.name, out, candidates=candidates,
                                  organelle_files=organelle_files, hosts=hosts,
                                  has_depth=has_depth, has_rrna_links=links is not None)
    raise remote_qc.RemoteWait(f"cloud QC request {rid} written to {cfg.raw['qc']['remote_outbox']}")


ORGANELLE_TYPES = ("plastid", "mitochondrion", "organelle_untyped")


def organelle_files(qc_dir: Path) -> set[str]:
    """Names of the small bins and circles the organelle track typed as an organelle."""
    return {r["file"] for r in read_tsv(qc_dir / "organelles" / "organelles.tsv")
            if r.get("file") and r.get("category") in ORGANELLE_TYPES}


def read_tsv(path: Path) -> list[dict]:
    import csv
    if not path.exists():
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# =========================================================================== place

def stage_place(ctx: Context, out: Path) -> dict:
    """Marker naming and tree placement (algae_markers), then the genome-level ANI check
    (genome_ani) when [ani] db is set. Each part is skipped on its own when not configured."""
    cfg = ctx.cfg
    result = _place_markers(ctx, out)
    if cfg.raw["ani"]["db"]:
        # Optional and re-runnable later (python -m pilot_runner ani): a failure here, such as
        # a catalog being rebuilt, is recorded but does not fail the job and its placement.
        try:
            result.update(run_ani(ctx.cfg, ctx.job.name, ctx.stage_dir("qc") / "euk_qc",
                                  ctx.stage_dir("bin") / "kept_bins", out / "ani",
                                  lambda cmd: ctx.check("place", ctx.run("place", cmd), "genome_ani"),
                                  ctx.threads))
        except StageError as exc:   # Stopped (Ctrl+C, STOP file) is not a StageError and goes through
            log.warning("%s: genome ANI check failed (%s); run `pilot_runner ani` later", ctx.job.name, exc)
            shutil.rmtree(out / "ani", ignore_errors=True)
            result["ani_error"] = str(exc)[:300]
    return result


def _linked_18s_inputs(qc_dir: Path, bins: set[str], inp: Path) -> int:
    """One FASTA per bin with the 18S that `euk_qc link-rrna` tied to it from outside the bins,
    so algae_markers names it. Kept apart from the bin itself: the report shows it separately."""
    src = qc_dir / "rrna_links.out" / "linked_18s.fa"
    if not src.is_file():
        return 0
    by_bin: dict[str, list[str]] = {}
    name = ""
    for line in src.read_text(encoding="ascii").splitlines():
        if line.startswith(">"):
            name = line[1:].split("|", 1)[0]
        if name in bins:
            by_bin.setdefault(name, []).append(line.replace("|", "_"))
    for b, lines in by_bin.items():
        (inp / f"{b}{LINKED_18S_SUFFIX}.fa").write_text("\n".join(lines) + "\n", encoding="ascii")
    return len(by_bin)


def _place_markers(ctx: Context, out: Path) -> dict:
    cfg = ctx.cfg
    p = cfg.raw["place"]
    if not p["refs"]:
        log.warning("%s: no [place] refs set; skipping tree placement", ctx.job.name)
        return {"skipped": "no references configured", "placed_bins": 0}
    qc_dir = ctx.stage_dir("qc")
    qc_state = {}
    try:
        qc_state = {r["bin"]: r for r in read_tsv(qc_dir / "euk_qc" / "summary.tsv")}
    except OSError:
        pass
    want = {b for b, row in qc_state.items() if row.get("tier") in cfg.raw["qc"]["place_tiers"]}
    nuclear = set(want)
    want |= organelle_files(qc_dir)     # linear organelle bins too, so their rbcL / plastid 16S are named
    inp = out / "input"
    inp.mkdir()
    n = 0
    # Bins are taken from the solver's output (qc/bins holds copies of the same files, but it
    # is not archived, so a job restored from the data disk only has kept_bins).
    for f in list_fasta(ctx.stage_dir("bin") / "kept_bins"):
        if bin_name(f) in want or _is_circular(cfg, f):
            shutil.copy2(f, inp / f.name)
            n += 1
    if n == 0:
        return {"placed_bins": 0}
    _linked_18s_inputs(qc_dir, nuclear, inp)
    cmd = [cfg.tool("python"), "-m", "algae_markers"]
    if p["tool_dir"]:
        cmd += ["--tool-dir", str(p["tool_dir"])]
    cmd += ["run", str(inp), "--refs", str(p["refs"]), "--out", str(out / "markers"),
            "--threads", str(ctx.threads), "--tree", p["tree"]] + [str(a) for a in p["extra_args"]]
    res = ctx.run("place", cmd)
    ctx.check("place", res, "algae_markers")
    rows = [r for r in read_tsv(out / "markers" / "bins.tsv")
            if not r.get("bin", "").endswith(LINKED_18S_SUFFIX)]
    return {"placed_bins": n, "bins_with_markers": sum(1 for r in rows if r.get("n_18S") not in ("", "0")
                                                       or r.get("n_rbcL") not in ("", "0")
                                                       or r.get("n_16S_plastid") not in ("", "0"))}


def ani_inputs(cfg: Config, qc_dir: Path, kept_bins: Path) -> dict[str, Path]:
    """bin -> FASTA to compare: euk_qc's cleaned nuclear contigs (organelles, bacteria and
    host removed) of each bin in an [ani] tier, else the whole bin if euk_qc wrote no FASTA."""
    tiers = set(cfg.raw["ani"]["tiers"])
    rows = read_tsv(qc_dir / "summary.tsv")
    # euk_qc writes <bin>.nuclear.fa only for bins with nuclear contigs: when it wrote any,
    # a bin without one has no nuclear DNA and is left out. Whole bins are used only when
    # euk_qc wrote no FASTA at all (--no-fasta).
    fasta_on = any(qc_dir.glob("*.nuclear.fa")) if qc_dir.is_dir() else False
    whole = {bin_name(f): f for f in list_fasta(kept_bins)} if kept_bins.is_dir() and not fasta_on else {}
    out = {}
    for r in rows:
        b = r.get("bin", "")
        if not b or r.get("tier") not in tiers:
            continue
        nuc = qc_dir / f"{b}.nuclear.fa"
        if nuc.is_file() and nuc.stat().st_size > 0:
            out[b] = nuc
        elif b in whole:
            out[b] = whole[b]
    return out


def run_ani(cfg: Config, job_name: str, qc_dir: Path, kept_bins: Path, out: Path, run, threads: int) -> dict:
    """Compare a job's checked bins with the genome catalog; writes out/ani.tsv.

    `run(cmd)` runs the command and raises on failure (the place step's runner, or a plain
    subprocess for the back-fill command)."""
    a = cfg.raw["ani"]
    inputs = ani_inputs(cfg, qc_dir, kept_bins)
    if not inputs:
        return {"ani_bins": 0}
    inp = out / "input"
    if inp.exists():
        shutil.rmtree(inp)
    inp.mkdir(parents=True)
    for b, f in inputs.items():
        # named after the bin, so ani.tsv rows match euk_qc's and algae_markers' bin names
        shutil.copy2(f, inp / (b + (".fa.gz" if f.name.endswith(".gz") else ".fa")))
    cmd = [cfg.tool("python"), "-m", "genome_ani", "search", "--db", str(a["db"]), "--bins", str(inp),
           "--out", str(out), "--threads", str(max(1, min(int(threads), len(inputs)))),
           "--min-ani", str(a["min_ani"]), "--min-af", str(a["min_af"])] + [str(x) for x in a["extra_args"]]
    run(cmd)
    facts: dict = {}
    if a.get("skani_check"):
        facts = run_skani_check(cfg, job_name, out, inp, run)
    shutil.rmtree(inp, ignore_errors=True)   # copies of the bins
    rows = read_tsv(out / "ani.tsv")
    calls: dict[str, int] = {}
    for r in rows:
        calls[r.get("call", "?")] = calls.get(r.get("call", "?"), 0) + 1
    log.info("%s: genome ANI for %d bins: %s", job_name, len(rows),
             ", ".join(f"{v} {k}" for k, v in sorted(calls.items())) or "none")
    return {"ani_bins": len(rows), "ani_calls": calls, **facts}


def run_skani_check(cfg: Config, job_name: str, out: Path, inp: Path, run) -> dict:
    """pyskani's second opinion on the bins genome_ani flagged near the species line
    ([ani] skani_check). Writes out/skani_check.tsv; ani.tsv and the calls are not changed, and a
    failure here is recorded without failing the ANI step."""
    a = cfg.raw["ani"]
    genomes = os.path.expandvars(os.path.expanduser(a["skani_genomes"]))
    cmd = [cfg.tool("python"), "-m", "genome_ani", "skani-check", "--ani-dir", str(out), "--bins", str(inp),
           "--genomes-dir", genomes, "--min-ani", str(a["min_ani"]), "--min-af", str(a["min_af"])]
    try:
        run(cmd)
    except Exception as exc:
        log.warning("%s: skani check failed (ANI calls kept): %s", job_name, exc)
        return {"skani_error": str(exc)[:300]}
    flags: dict[str, int] = {}
    for r in read_tsv(out / "skani_check.tsv"):
        flags[r.get("flag", "?")] = flags.get(r.get("flag", "?"), 0) + 1
    if flags:
        log.info("%s: skani check: %s", job_name, ", ".join(f"{v} {k}" for k, v in sorted(flags.items())))
    return {"skani_flags": flags}


# =========================================================================== archive

def _top_level(*names):
    """A copytree ignore function that drops `names` only directly under the source folder."""
    root: list[str] = []

    def ignore(folder, entries):
        if not root:
            root.append(folder)
        return [e for e in entries if e in names] if folder == root[0] else []
    return ignore


_BIN_KEEP = ("kept_bins", "unified_manifest.json", "readout_ledger.json", "contigs.paths.tsv", "parked.paths.tsv")


ARCHIVE_STAMPS = "archived_from.json"


def read_archive_stamps(folder: Path) -> dict:
    """When the steps in an archive finished, as recorded by stage_archive ({} if unknown)."""
    try:
        return json.loads((folder / ARCHIVE_STAMPS).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def stage_archive(ctx: Context, out: Path, stamps: dict | None = None) -> dict:
    """Copy what is worth keeping from scratch to the data disk.

    `stamps` holds when assemble, bin and qc last finished. They are written next to the
    results so that a later restore from this archive can tell whether it is still current.
    """
    cfg = ctx.cfg
    stamps = stamps or {}
    old = ctx.stage_dir("archive")
    b = ctx.stage_dir("bin")
    (out / "bins").mkdir()
    for name in _BIN_KEEP:
        src = b / name
        if src.is_dir():
            shutil.copytree(src, out / "bins" / name)
        elif src.is_file():
            shutil.copy2(src, out / "bins" / name)
    q = ctx.stage_dir("qc")
    if q.is_dir():
        shutil.copytree(q, out / "qc", ignore=shutil.ignore_patterns("bins", "candidates.fa",
                                                                      "organelle_candidates"))
    pl = ctx.stage_dir("place")
    if (pl / "markers").is_dir():
        # markers/work holds a full copy of every placed bin and its BLAST database: as big as
        # the bins themselves, and only scratch for algae_markers.
        shutil.copytree(pl / "markers", out / "placement", ignore=_top_level("work"))
    if (pl / "ani").is_dir():
        shutil.copytree(pl / "ani", out / "ani", ignore=_top_level("input"))
    elif (old / "ani" / "ani.tsv").is_file() and stamps.get("qc") and \
            read_archive_stamps(old).get("qc") == stamps.get("qc"):
        # filled in by `pilot_runner ani` after the job finished, and the QC it read is unchanged
        shutil.copytree(old / "ani", out / "ani")
    if cfg.run["keep_graph"] and ctx.stage_dir("assemble").is_dir():
        _need_disk(out, sum(f.stat().st_size for f in ctx.stage_dir("assemble").rglob("*") if f.is_file()) / 1e9,
                   float(cfg.run["min_free_data_gb"]), "the assembly graph")
        shutil.copytree(ctx.stage_dir("assemble"), out / "graph")
    elif cfg.run["keep_graph"] and (old / "graph").is_dir() and stamps.get("assemble") and \
            read_archive_stamps(old).get("assemble") == stamps.get("assemble"):
        # Redone from bin, qc or place without the graph in scratch: the archived graph is still
        # the current one. Copy it over (not move) so a failed archive leaves the old one whole.
        shutil.copytree(old / "graph", out / "graph")
    n = write_sightings(ctx.job, out / "bins", out / "qc", out / "sightings",
                        cfg.raw["sightings"], shards_dir=b / "unbinned_shards")
    (out / ARCHIVE_STAMPS).write_text(json.dumps(stamps, indent=1), encoding="utf-8")
    res = {"results": str(ctx.stage_dir("archive"))}
    if n is not None:
        res["sightings"] = n
    return res


STAGE_FUNCS = {
    "fetch": stage_fetch,
    "assemble": stage_assemble,
    "bin": stage_bin,
    "qc": stage_qc,
    "place": stage_place,
    "archive": stage_archive,
}
