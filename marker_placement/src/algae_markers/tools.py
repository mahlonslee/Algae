"""Locate and run the external programs (BLAST+, MAFFT, FastTree, IQ-TREE).

All of them have official native Windows builds. Programs are found, in
order, in the directory given by --tool-dir, in ALGAE_MARKERS_TOOL_DIR, and on
PATH. On Windows shutil.which also tries .exe, .bat and .cmd, so MAFFT's
'mafft.bat' is found as 'mafft'.

Windows pitfall handled here: BLAST splits the -db argument on spaces (it
accepts a list of databases), so a database under "C:\\LLM Projects\\..."
breaks. BLAST is therefore always run with its working directory set to the
database folder and given the bare database name.
"""

from __future__ import annotations

import os
import shutil
import subprocess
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


def makeblastdb(tools: Toolbox, fasta: Path, db_path: Path, dbtype: str) -> None:
    """Build a BLAST database. makeblastdb also splits -in on spaces, so the
    FASTA is given relative to the database folder (copied there if needed)."""
    cwd, name = blast_db_args(db_path)
    cwd.mkdir(parents=True, exist_ok=True)
    fasta = Path(fasta).resolve()
    if fasta.parent != cwd:
        local = cwd / (name + ".input.fasta")
        shutil.copyfile(fasta, local)
        fasta = local
    if " " in fasta.name:
        raise ToolError(f"FASTA file name must not contain spaces: {fasta.name}")
    # Version 4 databases have no LMDB index (.ndb/.nos/.not). Nothing here
    # looks sequences up by accession or taxid, and the LMDB step fails with
    # "Database memory map file error" on some hosts (seen on GitHub's
    # Ubuntu runners with BLAST 2.12).
    # An explicit -title: without one, BLAST 2.16 builds have been reported
    # to fail with "Database memory map file error".
    run([tools.find("makeblastdb"), "-in", fasta.name, "-dbtype", dbtype, "-blastdb_version", "4",
         "-title", name, "-out", name], cwd=cwd)
