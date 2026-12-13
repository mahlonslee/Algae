"""Moving assemblies between machines: assemble on a rented Linux machine, finish on the PC.

On the cloud machine, `run --until assemble` downloads and assembles each job as usual, then
exports its graph to `<export>/<job>/` (default `<data>/graphs`) with a `graph.json` manifest
and frees the scratch. Nothing after assembly runs there.

On the PC, `import-graphs --from <folder>` checks each exported graph against its manifest
(sizes and SHA-256), copies it to the job's results folder on the data disk and records fetch
and assembly as done, with the cloud's timings and memory. The next `run` restores the graph to
scratch by itself (the same path a `reset --from bin` uses) and starts the job at binning.

A graph is only taken if it was made under the same read cap and from the same runs the PC
would use, so a cloud assembly can stand in for a local one exactly.
"""

from __future__ import annotations

import hashlib
import json
import logging
import platform
import shutil
from pathlib import Path

from . import __version__
from .config import Config
from .jobs import Job
from .stages import ARCHIVE_STAMPS, read_archive_stamps
from .state import StateStore, now
from .system import atomic_write_json, promote_dir, remove_tree

log = logging.getLogger("pilot_runner")

MANIFEST = "graph.json"
FORMAT = 1


def _stamp(stage_state: dict) -> str:
    # same as runner._stamp; repeated here to keep this module free of the runner
    return f"{stage_state.get('finished', '')}#{stage_state.get('attempts', 0)}"


def sha256(path: Path, chunk: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                return h.hexdigest()
            h.update(b)


def file_table(folder: Path) -> dict:
    return {p.relative_to(folder).as_posix(): {"bytes": p.stat().st_size, "sha256": sha256(p)}
            for p in sorted(folder.rglob("*")) if p.is_file()}


def export_dir(cfg: Config, export: str | Path | None) -> Path:
    return Path(export) if export else cfg.data / "graphs"


def is_exported(dest: Path, job: Job) -> bool:
    return (dest / job.name / MANIFEST).is_file()


def export_graph(cfg: Config, job: Job, st: dict, graph: Path, dest: Path) -> Path:
    """Copy a finished assembly to dest/<job>/graph with its manifest. Returns the job folder."""
    final = dest / job.name
    partial = dest / (job.name + ".partial")
    remove_tree(partial)
    partial.mkdir(parents=True)
    shutil.copytree(graph, partial / "graph")
    s = st["stages"]
    manifest = {
        "format": FORMAT,
        "job": job.name,
        "runs": [r.acc for r in job.runs],
        "cap_gbp": job.cap_gbp,
        "max_ram_gb": cfg.run["max_ram_gb"],
        "threads": cfg.run["threads"],
        "assemble_command": cfg.raw["commands"]["assemble"],
        "made_on": {"host": platform.node(), "system": platform.platform(), "machine": platform.machine(),
                    "python": platform.python_version(), "pilot_runner": __version__},
        "exported": now(),
        "fetch": {k: s["fetch"].get(k) for k in ("finished", "seconds", "facts")},
        "assemble": {k: s["assemble"].get(k) for k in ("finished", "seconds", "facts")},
        "files": file_table(partial / "graph"),
    }
    atomic_write_json(partial / MANIFEST, manifest)
    promote_dir(partial, final)
    return final


class ImportProblem(Exception):
    pass


def read_manifest(folder: Path) -> dict:
    try:
        m = json.loads((folder / MANIFEST).read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise ImportProblem(f"no readable {MANIFEST} ({exc})")
    if m.get("format") != FORMAT:
        raise ImportProblem(f"{MANIFEST} format {m.get('format')!r}, this runner reads {FORMAT}")
    return m


def verify(folder: Path, m: dict) -> None:
    graph = folder / "graph"
    want = m.get("files") or {}
    if not want:
        raise ImportProblem("the manifest lists no files")
    have = {p.relative_to(graph).as_posix() for p in graph.rglob("*") if p.is_file()} if graph.is_dir() else set()
    missing = sorted(set(want) - have)
    if missing:
        raise ImportProblem(f"{len(missing)} file(s) missing, e.g. {missing[0]} (incomplete download?)")
    for rel, f in want.items():
        p = graph / rel
        if p.stat().st_size != f["bytes"]:
            raise ImportProblem(f"{rel}: {p.stat().st_size} bytes, the manifest says {f['bytes']} (incomplete download?)")
        if sha256(p) != f["sha256"]:
            raise ImportProblem(f"{rel}: checksum differs from the manifest (damaged in transfer?)")


def check_matches(cfg: Config, job: Job, m: dict) -> None:
    if m.get("job") != job.name:
        raise ImportProblem(f"the manifest is for {m.get('job')}, not {job.name}")
    if list(m.get("runs") or []) != [r.acc for r in job.runs]:
        raise ImportProblem(f"made from runs {m.get('runs')}, this job has {[r.acc for r in job.runs]}")
    if abs(float(m.get("cap_gbp") or 0) - job.cap_gbp) > 1e-6:
        raise ImportProblem(f"assembled with a {m.get('cap_gbp')} Gbp read cap, this job's cap is "
                            f"{job.cap_gbp:g} Gbp (set the same cap_gbp, or use --force)")


def import_graph(cfg: Config, store: StateStore, job: Job, folder: Path, *, force: bool = False) -> str:
    """Take one exported graph. Returns 'imported' or 'skipped: <why>'; raises ImportProblem."""
    m = read_manifest(folder)
    st = store.load(job.name)
    if st["stages"]["assemble"]["status"] == "done" and not force:
        return "skipped: already assembled here (use --force to replace it)"
    if st["status"] == "running":
        return "skipped: the job is running"
    try:
        check_matches(cfg, job, m)
    except ImportProblem:
        if not force:
            raise
    verify(folder, m)

    archive = cfg.results_dir / job.name
    target = archive / "graph"
    partial = archive / "graph.partial"
    archive.mkdir(parents=True, exist_ok=True)
    remove_tree(partial)
    shutil.copytree(folder / "graph", partial)
    promote_dir(partial, target)
    shutil.copy2(folder / MANIFEST, archive / MANIFEST)

    when = now()

    def record(s: dict) -> None:
        for stage in ("fetch", "assemble"):
            src = m.get(stage) or {}
            facts = dict(src.get("facts") or {})
            facts.update(where="imported", made_on=(m.get("made_on") or {}).get("system", ""),
                         imported_from=str(folder))
            x = s["stages"][stage]
            x.update(status="done", finished=when, seconds=src.get("seconds"), facts=facts, error="")
            x["attempts"] = x.get("attempts", 0) + 1
        for stage in ("bin", "qc", "place", "archive"):     # anything made from an older graph
            s["stages"][stage].update(status="pending", error="")
        s.update(status="pending", error="")
        s["history"].append(f"{when} fetch and assemble imported from {folder} "
                            f"(made on {(m.get('made_on') or {}).get('host', '?')})")
    st = store.update(job.name, record)
    stamps = read_archive_stamps(archive)
    stamps["assemble"] = _stamp(st["stages"]["assemble"])
    atomic_write_json(archive / ARCHIVE_STAMPS, stamps)
    # a graph left in scratch by an earlier local attempt would otherwise be used instead
    remove_tree(cfg.work / job.name)
    return "imported"


def find_exports(src: Path) -> dict[str, Path]:
    return {p.parent.name: p.parent for p in sorted(src.glob(f"*/{MANIFEST}"))}
