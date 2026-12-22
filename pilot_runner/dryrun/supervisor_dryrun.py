"""Dry run of the supervisor through its command line, on stand-in tools.

    python pilot_runner/dryrun/supervisor_dryrun.py "C:\\some folder\\sup dryrun" [--resman PATH\\resman.py]

Everything happens inside the folder given (it must not exist yet, or be empty). Six jobs, two
lanes, the stand-in tools of the unit tests with a slow assembler. With --resman, every assembly
goes through that resman (a small charge: 2 GB, 1 thread), as the real pilot's would.

Scenarios, on one data folder, as an operator would meet them:
  1  two lanes without resman are refused (only without --resman)
  2  a run starts; `status` works; two jobs assemble at once, never more; a plain runner is refused
  3  the supervisor is killed; its workers carry on; a new supervisor takes over
  4  `stop`: nothing new starts, workers finish their step, the supervisor ends
  5  `stop --now`: the workers and their tools end at once
  6  the list is finished; every job is done, with results, and no scratch or process is left
It prints one line per check and ends with exit code 0 only if all passed.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
sys.path.insert(0, str(PKG / "src"))
sys.path.insert(0, str(PKG / "tests"))

from conftest import base_config, calls, write_shortlist, write_toml   # noqa: E402
from pilot_runner.config import load_config                            # noqa: E402
from pilot_runner.runner import active_workers                         # noqa: E402
from pilot_runner.state import StateStore                              # noqa: E402

NAMES = [f"SRR90000{i:02d}" for i in range(6)]
RESULTS: list[tuple[bool, str]] = []


def check(ok: bool, what: str) -> bool:
    RESULTS.append((bool(ok), what))
    print(("PASS  " if ok else "FAIL  ") + what, flush=True)
    return bool(ok)


def wait_for(pred, timeout: float, step: float = 0.2) -> bool:
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if pred():
            return True
        time.sleep(step)
    return False


def processes_mentioning(text: str) -> list[str]:
    """Command lines of running processes that name the dry-run folder (not this script)."""
    me = os.getpid()
    out = []
    if os.name == "nt":
        ps = ("Get-CimInstance Win32_Process | Where-Object { $_.CommandLine -like '*" + text.replace("'", "''")
              + "*' } | ForEach-Object { \"$($_.ProcessId)`t$($_.CommandLine)\" }")
        res = subprocess.run(["powershell", "-NoProfile", "-Command", ps], capture_output=True, text=True)
        for line in res.stdout.splitlines():
            pid, _, cmd = line.partition("\t")
            if pid.strip().isdigit() and int(pid) != me and "Get-CimInstance" not in cmd \
                    and "supervisor_dryrun" not in cmd:
                out.append(cmd.strip())
    else:
        for p in Path("/proc").iterdir():
            if p.name.isdigit() and int(p.name) != me:
                try:
                    cmd = (p / "cmdline").read_bytes().replace(b"\0", b" ").decode(errors="replace")
                except OSError:
                    continue
                if text in cmd and "supervisor_dryrun" not in cmd:
                    out.append(cmd.strip())
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("folder")
    ap.add_argument("--resman", help="path to resman.py: assemblies go through it")
    ap.add_argument("--assemble-seconds", type=float, default=8.0)
    a = ap.parse_args()
    root = Path(a.folder).resolve()
    if root.exists() and any(root.iterdir()):
        print(f"{root} is not empty; give a new folder")
        return 2
    root.mkdir(parents=True, exist_ok=True)
    tag = str(root)

    raw = base_config(root)
    write_shortlist(Path(raw["paths"]["shortlist"]),
                    [(i + 1, n, "A_coverage_ready", 4.0, "PAIRED") for i, n in enumerate(NAMES)])
    raw["env"]["FAKE_SLEEP"] = f"bm-graph:{a.assemble_seconds:g}"
    if a.resman:
        raw["commands"]["assemble"] = ["{python}", str(Path(a.resman).resolve()), "run", "--name", "supdry-{job}",
                                       "--ram", "2", "--threads", "1", "--die", "any", "--tags", "dryrun",
                                       "--"] + raw["commands"]["assemble"]
    toml = root / "pilot.toml"
    try:
        write_toml(toml, raw)
        cfg = load_config(toml)
        cfg.command("assemble", job="x", out="x", threads=1, pairs="x", max_bases=1, max_ram_gb=0, ram_target_gb="0")
    except Exception as exc:                      # noqa: BLE001 - e.g. no {job} placeholder: use one name
        if not a.resman:
            raise
        print(f"note: per-job resman names not possible here ({exc}); using one name")
        raw["commands"]["assemble"][4] = "supdry"
        write_toml(toml, raw)
        cfg = load_config(toml)
    store = StateStore(cfg.state_dir)
    env = dict(os.environ, PYTHONPATH=str(PKG / "src") + os.pathsep + os.environ.get("PYTHONPATH", ""))
    logdir = root / "dryrun logs"
    logdir.mkdir()
    n_log = [0]

    def sup(*args, wait: float | None = None):
        cmd = [sys.executable, "-m", "pilot_runner.supervisor", *args, "--config", str(toml)]
        if wait is not None:
            return subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=wait)
        n_log[0] += 1
        fh = open(logdir / f"supervisor-{n_log[0]}.log", "w", encoding="utf-8")
        return subprocess.Popen(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)

    def run_args():
        return ["run", "--lanes", "2", "--poll", "1"] + ([] if a.resman else ["--unmanaged"])

    def status_file() -> dict:
        try:
            return json.loads((cfg.data / "supervisor" / "status.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return {}

    def assembling() -> list[str]:
        return [r["job"] for r in status_file().get("running", []) if r.get("step") == "assemble"]

    def done() -> list[str]:
        return [n for n in NAMES if store.path(n).exists() and store.load(n)["status"] == "done"]

    # 1 ------------------------------------------------------------------------------------------
    if not a.resman:
        r = sup("run", "--lanes", "2", wait=60)
        check(r.returncode == 2 and not list(cfg.state_dir.glob("*.json")),
              f"1  two lanes without resman are refused (exit {r.returncode})")

    # 2 ------------------------------------------------------------------------------------------
    p = sup(*run_args())
    most = [0]

    def two_at_once():
        most[0] = max(most[0], len(assembling()))
        return most[0] >= 2
    check(wait_for(two_at_once, 120), "2a two jobs assemble at the same time")
    r = sup("status", wait=60)
    check(r.returncode == 0 and any(n in r.stdout for n in NAMES), "2b `status` answers while the run is on")
    r = subprocess.run([sys.executable, "-m", "pilot_runner", "run", "--config", str(toml)], env=env,
                       capture_output=True, text=True, timeout=60)
    check(r.returncode == 3, f"2c a plain runner on the same data folder is refused (exit {r.returncode})")
    wait_for(lambda: (two_at_once(), len(done()) >= 1)[1], 180)
    check(most[0] == 2 and len(done()) >= 1, f"2d never more than two assemblies at once (most seen: {most[0]})")

    # 3 ------------------------------------------------------------------------------------------
    seen = set(assembling())
    wait_for(lambda: (set(assembling()) - seen) & set(active_workers(cfg)), 180)   # an assembly that just began
    before = set(active_workers(cfg))
    p.kill()
    p.wait(timeout=30)
    time.sleep(2)
    alive = set(active_workers(cfg))
    check(bool(before) and alive >= before,
          f"3a supervisor killed; its workers carry on (before {sorted(before)}, 2 s later {sorted(alive)})")
    p = sup(*run_args())
    n_before = len(done())
    check(wait_for(lambda: len(done()) > n_before, 180) and p.poll() is None,
          "3b a new supervisor takes over and jobs keep finishing")

    # 4 ------------------------------------------------------------------------------------------
    r = sup("stop", wait=60)
    ended = wait_for(lambda: p.poll() is not None, 240)
    check(r.returncode == 0 and ended and not active_workers(cfg),
          f"4  `stop`: workers finish their step and the supervisor ends (exit {p.poll()})")
    left = [n for n in NAMES if n not in done()]
    if not check(bool(left), f"   (jobs still to do for the next scenarios: {len(left)})"):
        print("   the list finished before `stop` took hold; raise --assemble-seconds")

    # 5 ------------------------------------------------------------------------------------------
    if p.poll() is None:
        p.kill()
    p = sup(*run_args())
    if wait_for(lambda: set(assembling()) & set(active_workers(cfg)), 120):
        time.sleep(1)
        t0 = time.monotonic()
        r = sup("stop", "--now", wait=120)
        gone = wait_for(lambda: not active_workers(cfg) and p.poll() is not None, 60)
        tools = [c for c in processes_mentioning(tag) if "bm-graph" in c]
        check(r.returncode == 0 and gone and not tools,
              f"5  `stop --now`: workers and their tools ended in {time.monotonic() - t0:.0f} s "
              f"(exit {r.returncode}, tools left: {len(tools)})")
        if r.returncode != 0 or tools:
            print(r.stdout[-2000:], *tools, sep="\n")
    else:
        check(False, "5  `stop --now`: no assembly was running to stop")

    # 6 ------------------------------------------------------------------------------------------
    if p.poll() is None:
        p.kill()
    p = sup(*run_args())
    finished = wait_for(lambda: p.poll() is not None, 600)
    check(finished and p.returncode == 0, f"6a the list is finished (exit {p.poll()})")
    states = {n: store.load(n) for n in NAMES if store.path(n).exists()}
    bad = {n: (s["status"], s.get("error", "")) for n, s in states.items() if s["status"] != "done"}
    check(len(states) == len(NAMES) and not bad, f"6b every job is done {bad or ''}")
    check(all((cfg.results_dir / n / "bins" / "kept_bins").is_dir() for n in NAMES), "6c every job has its results")
    check(not any((cfg.work / n).exists() for n in NAMES), "6d no scratch is left")
    time.sleep(2)
    leftover = processes_mentioning(tag)
    check(not active_workers(cfg) and not leftover, f"6e no process is left ({len(leftover)})")
    for c in leftover:
        print("   left:", c[:300])
    per_job = {n: sum(1 for c in calls(root) if c["tool"] == "bm-graph" and n in json.dumps(c)) for n in NAMES}
    print("assembler calls per job (more than 1 only where a scenario cut one short):", per_job)
    r = sup("status", wait=60)
    print(r.stdout.strip()[-1500:])
    failed = [w for ok, w in RESULTS if not ok]
    print(f"\n{len(RESULTS) - len(failed)} of {len(RESULTS)} checks passed" + ("" if not failed else "; FAILED: " + "; ".join(failed)))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
