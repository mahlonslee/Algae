"""Locate and run the external programs (BLAST+, MAFFT, FastTree, IQ-TREE).

All of them have official native Windows builds. Programs are found, in
order, in the directory given by --tool-dir, in ALGAE_MARKERS_TOOL_DIR, and on
PATH. On Windows shutil.which also tries .exe, .bat and .cmd, so MAFFT's
'mafft.bat' is found as 'mafft'.

Windows pitfall handled here: BLAST cannot use paths containing spaces, such
as "C:\\LLM Projects\\...". All BLAST calls therefore run in a scratch folder
without spaces (see run_blast and makeblastdb below). The scratch folder is
the system temp folder, or ALGAE_MARKERS_SCRATCH if set.
"""

from __future__ import annotations

import atexit
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

TOOL_CANDIDATES = {
    "blastn": ["blastn"],
    "tblastn": ["tblastn"],
    "makeblastdb": ["makeblastdb"],
    "mafft": ["mafft", "mafft.bat"],
    "fasttree": ["FastTree", "fasttree", "FastTreeMP"],
    "iqtree": ["iqtree3", "iqtree2", "iqtree"],
}


class ToolError(RuntimeError):
    pass


@dataclass
class Toolbox:
    tool_dir: Path | None = None

    def find(self, name: str, required: bool = True) -> str | None:
        dirs: list[str] = []
        if self.tool_dir:
            dirs.append(str(self.tool_dir))
        env = os.environ.get("ALGAE_MARKERS_TOOL_DIR")
        if env:
            dirs.append(env)
        for cand in TOOL_CANDIDATES.get(name, [name]):
            for d in dirs:
                hit = shutil.which(cand, path=d)
                if hit:
                    return hit
            hit = shutil.which(cand)
            if hit:
                return hit
        if required:
            raise ToolError(
                f"'{name}' not found. Install it, put it on PATH, or pass --tool-dir. "
                "See marker_placement/README.md, 'Installing the tools'."
            )
        return None

    def available(self, *names: str) -> bool:
        return all(self.find(n, required=False) for n in names)


def run(cmd: Sequence[str], cwd: Path | None = None, stdout_path: Path | None = None) -> str:
    """Run a command without a shell. Raises ToolError with stderr on failure."""
    cmd = [str(c) for c in cmd]
    try:
        if stdout_path is not None:
            with open(stdout_path, "wb") as out:
                proc = subprocess.run(cmd, cwd=cwd, stdout=out, stderr=subprocess.PIPE)
            stdout = ""
        else:
            proc = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            stdout = proc.stdout.decode("utf-8", "replace")
    except OSError as exc:  # missing binary, bad path
        raise ToolError(f"could not start {cmd[0]}: {exc}") from exc
    if proc.returncode != 0:
        err = proc.stderr.decode("utf-8", "replace").strip()
        raise ToolError(f"{Path(cmd[0]).name} failed ({proc.returncode}): {err[-2000:]}")
    return stdout


def blast_db_args(db_path: Path) -> tuple[Path, str]:
    """(working directory, bare db name) for a BLAST database path."""
    db_path = Path(db_path).resolve()
    return db_path.parent, db_path.name


# ---------------------------------------------------------------------------
# Space-free staging for BLAST.
#
# BLAST+ treats a space in a database path as a separator between database
# names, and newer releases (2.16 on Ubuntu 26.04) resolve the database to an
# absolute path internally even when given a bare name, failing with
# "Database memory map file error" whenever any folder above it has a space,
# as "C:\LLM Projects\..." does. So every BLAST call runs in a scratch folder
# without spaces: databases are built there and moved into place, and
# searched databases are copied there once per process.

_SCRATCH: Path | None = None
_STAGED: dict[tuple[str, float], Path] = {}


def scratch_root() -> Path:
    """A private scratch folder whose path has no spaces."""
    global _SCRATCH
    if _SCRATCH is None:
        base = os.environ.get("ALGAE_MARKERS_SCRATCH") or tempfile.gettempdir()
        if " " in str(Path(base).resolve()):
            raise ToolError(
                f"the scratch folder '{base}' has a space in its path, which BLAST cannot use. "
                "Set ALGAE_MARKERS_SCRATCH to a folder without spaces, e.g. C:\\bio\\tmp."
            )
        _SCRATCH = Path(tempfile.mkdtemp(prefix="algae_markers_", dir=base)).resolve()
        atexit.register(shutil.rmtree, _SCRATCH, True)
    return _SCRATCH


def _needs_staging(path: Path) -> bool:
    return " " in str(Path(path).resolve())


def _db_files(db_path: Path) -> list[Path]:
    cwd, name = blast_db_args(db_path)
    return [f for f in cwd.iterdir()
            if f.name.startswith(name + ".") and not f.name.endswith((".fasta", ".fasta.gz"))]


def staged_db(db_path: Path) -> tuple[Path, str]:
    """(working directory, bare name) of a copy of the database in a folder
    without spaces; the database itself if its path has none."""
    cwd, name = blast_db_args(db_path)
    if not _needs_staging(cwd):
        return cwd, name
    files = _db_files(db_path)
    if not files:
        raise ToolError(f"no BLAST database files for {db_path}")
    key = (str(Path(db_path).resolve()), max(f.stat().st_mtime for f in files))
    if key not in _STAGED:
        dest = Path(tempfile.mkdtemp(prefix="db_", dir=scratch_root()))
        for f in files:
            shutil.copyfile(f, dest / f.name)
        _STAGED[key] = dest
    return _STAGED[key], name


def run_blast(
    tools: Toolbox,
    program: str,
    db_path: Path,
    query: Path,
    out: Path,
    args: Sequence[str],
) -> None:
    """Run blastn/tblastn with query, database and output all on paths
    without spaces, copying in and out of the scratch folder when needed."""
    cwd, name = staged_db(db_path)
    query, out = Path(query).resolve(), Path(out).resolve()
    if _needs_staging(query) or _needs_staging(out):
        tmp = Path(tempfile.mkdtemp(prefix="q_", dir=scratch_root()))
        try:
            q2 = tmp / "query.fa"
            shutil.copyfile(query, q2)
            o2 = tmp / "out.tsv"
            run([tools.find(program), "-query", str(q2), "-db", name, "-out", str(o2), *args], cwd=cwd)
            shutil.copyfile(o2, out)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    else:
        run([tools.find(program), "-query", str(query), "-db", name, "-out", str(out), *args], cwd=cwd)


def makeblastdb(tools: Toolbox, fasta: Path, db_path: Path, dbtype: str) -> None:
    """Build a BLAST database at db_path (a folder plus bare name). Built in
    the scratch folder when the destination path has spaces, then moved."""
    target, name = blast_db_args(db_path)
    target.mkdir(parents=True, exist_ok=True)
    if " " in name:
        raise ToolError(f"database name must not contain spaces: {name}")
    staging = _needs_staging(target) or _needs_staging(fasta)
    work = Path(tempfile.mkdtemp(prefix="mkdb_", dir=scratch_root())) if staging else target
    try:
        src = Path(fasta).resolve()
        local = work / (name + ".input.fasta")
        if src.parent != work:
            shutil.copyfile(src, local)
        else:
            local = src
        # Version 4 databases have no LMDB index; nothing here looks sequences
        # up by accession or taxid. -title avoids a reported 2.16 failure.
        run([tools.find("makeblastdb"), "-in", local.name, "-dbtype", dbtype, "-blastdb_version", "4",
             "-title", name, "-out", name], cwd=work)
        if staging:
            for f in work.iterdir():
                if f.name.startswith(name + ".") and f != local:
                    shutil.move(str(f), str(target / f.name))
    finally:
        if staging:
            shutil.rmtree(work, ignore_errors=True)
