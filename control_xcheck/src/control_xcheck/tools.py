"""Running the independent tools. Each step is skipped when its output already exists, so a
run can be repeated after an interruption. Tool paths come from environment variables, so each
tool can live in its own conda environment (Tiara needs Python 3.8, EukCC 2 needs 3.10 to 3.12):

    XC_COMPLEASM  XC_EUKCC  XC_TIARA  XC_SKANI  XC_DATASETS     (default: the name on PATH)
    EUKCC2_DB     the EukCC 2 database folder
    XC_BUSCO_LIB  where compleasm keeps its lineage sets
"""

from __future__ import annotations

import json
import os
import shlex
import shutil
import subprocess
import sys
import time
import zipfile
from pathlib import Path

from . import parsers

TOOLS = {"compleasm": "XC_COMPLEASM", "eukcc": "XC_EUKCC", "tiara": "XC_TIARA",
         "skani": "XC_SKANI", "datasets": "XC_DATASETS"}


def tool(name: str) -> list[str]:
    v = os.environ.get(TOOLS[name], "").strip()
    return shlex.split(v) if v else [name]


def have(name: str) -> bool:
    exe = tool(name)[0]
    return bool(shutil.which(exe) or Path(exe).is_file())


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, file=sys.stderr, flush=True)


def run(cmd: list[str], logfile: Path, timeout_h: float | None = None) -> int:
    logfile.parent.mkdir(parents=True, exist_ok=True)
    log("$ " + " ".join(shlex.quote(c) for c in cmd))
    t0 = time.time()
    with open(logfile, "a") as fh:
        fh.write("$ " + " ".join(shlex.quote(c) for c in cmd) + "\n")
        fh.flush()
        try:
            rc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT,
                                timeout=timeout_h * 3600 if timeout_h else None).returncode
        except subprocess.TimeoutExpired:
            fh.write(f"timed out after {timeout_h} h\n")
            rc = 124
    log(f"  exit {rc} after {(time.time() - t0) / 60:.1f} min (log: {logfile})")
    return rc


# --------------------------------------------------------------------------- per-genome tools

def run_compleasm(fasta: Path, out: Path, lineages: list[str], odb: str, threads: int,
                  timeout_h: float | None = None) -> dict | None:
    """compleasm once per lineage set, each in its own folder (compleasm deletes summary.txt
    when it starts); returns the per-lineage summaries merged."""
    merged: dict[str, dict] = {}
    for lin in lineages:
        d = out / lin
        summary = d / "summary.txt"
        got = parsers.read_compleasm_summary(summary) if summary.is_file() else {}
        if not parsers.lineage_key(got, lin):
            cmd = tool("compleasm") + ["run", "-a", str(fasta), "-o", str(d), "-l", lin, "--odb", odb,
                                       "-t", str(threads)]
            lib = os.environ.get("XC_BUSCO_LIB")
            if lib:
                cmd += ["-L", lib]
            run(cmd, out / f"{lin}.log", timeout_h)
            got = parsers.read_compleasm_summary(summary) if summary.is_file() else {}
        merged.update(got)
    return merged or None


def run_eukcc(fasta: Path, out: Path, threads: int, clade: str | None = None,
              timeout_h: float | None = None) -> dict | None:
    res = out / "eukcc.tsv"          # EukCC 2.3.1; some 2.x releases wrote eukcc.csv (also tab-separated)
    if not res.is_file() and (out / "eukcc.csv").is_file():
        res = out / "eukcc.csv"
    if not res.is_file():
        db = os.environ.get("EUKCC2_DB", "")
        cmd = tool("eukcc") + ["single", "--out", str(out), "--threads", str(threads)]
        if db:
            cmd += ["--db", db]
        if clade:
            cmd += ["--clade", clade]
        run(cmd + [str(fasta)], out.parent / f"{out.name}.log", timeout_h)
        if not res.is_file() and (out / "eukcc.csv").is_file():
            res = out / "eukcc.csv"
    return parsers.read_eukcc(res) if res.is_file() else None


def run_tiara(fasta: Path, out: Path, threads: int, lengths: dict[str, int],
              timeout_h: float | None = None) -> dict | None:
    res = out / "tiara.txt"
    if not res.is_file():
        out.mkdir(parents=True, exist_ok=True)
        tmp = out / "tiara.txt.tmp"
        rc = run(tool("tiara") + ["-i", str(fasta), "-o", str(tmp), "-t", str(threads)],
                 out.parent / f"{out.name}.log", timeout_h)
        if rc == 0 and tmp.is_file():
            tmp.replace(res)
    return parsers.read_tiara(res, lengths) if res.is_file() else None


def run_skani(refs: list[Path], fasta: Path, out: Path, threads: int) -> list[dict] | None:
    res = out / "skani.tsv"
    if not res.is_file() and refs:
        out.mkdir(parents=True, exist_ok=True)
        tmp = out / "skani.tsv.tmp"
        rc = run(tool("skani") + ["dist", "-t", str(threads), "-q", str(fasta), "-r", *map(str, refs),
                                  "-o", str(tmp)], out.parent / f"{out.name}.log")
        if rc == 0 and tmp.is_file():
            tmp.replace(res)
    return parsers.read_skani(res) if res.is_file() else None


# --------------------------------------------------------------------------- references from NCBI

LEVELS = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}


def pick_assembly(reports: list[dict]) -> dict | None:
    """The reference genome first, then RefSeq over GenBank, then assembly level, then contig N50."""
    def key(r):
        info = r.get("assembly_info", {})
        stats = r.get("assembly_stats", {})
        return (0 if info.get("refseq_category") == "reference genome" else 1,
                0 if r.get("accession", "").startswith("GCF_") else 1,
                LEVELS.get(info.get("assembly_level", ""), 9),
                -int(stats.get("contig_n50") or 0))
    reports = [r for r in reports if r.get("accession")]
    return sorted(reports, key=key)[0] if reports else None


def fetch_reference(ref: dict, outdir: Path) -> dict:
    """Download one reference genome with NCBI `datasets`. Returns a row for refs.tsv."""
    outdir.mkdir(parents=True, exist_ok=True)
    fna = outdir / f"{ref['label']}.fna"
    meta = outdir / f"{ref['label']}.json"
    if fna.is_file() and meta.is_file():
        return json.loads(meta.read_text())
    acc = ref.get("accession")
    if acc:
        args = ["summary", "genome", "accession", acc, "--as-json-lines"]
    else:
        args = ["summary", "genome", "taxon", str(ref["taxon"]), "--as-json-lines", "--exclude-atypical"]
    p = subprocess.run(tool("datasets") + args, capture_output=True, text=True, check=True)
    reports = [json.loads(line) for line in p.stdout.splitlines() if line.strip()]
    rep = pick_assembly(reports)
    if rep is None:
        raise RuntimeError(f"no assembly found for {ref}")
    acc = rep["accession"]
    z = outdir / f"{ref['label']}.zip"
    subprocess.run(tool("datasets") + ["download", "genome", "accession", acc, "--include", "genome",
                                       "--filename", str(z)], check=True)
    with zipfile.ZipFile(z) as zf:
        names = [n for n in zf.namelist() if n.endswith((".fna", ".fa", ".fasta"))]
        if not names:
            raise RuntimeError(f"{acc}: no FASTA in the download")
        with open(fna, "wb") as dst:
            for n in sorted(names):
                with zf.open(n) as src:
                    shutil.copyfileobj(src, dst)
    z.unlink()
    gc, n50 = parsers.gc_and_n50(fna)
    row = {"label": ref["label"], "accession": acc,
           "organism": rep.get("organism", {}).get("organism_name", ""),
           "strain": (rep.get("organism", {}).get("infraspecific_names") or {}).get("strain", ""),
           "level": rep.get("assembly_info", {}).get("assembly_level", ""),
           "category": rep.get("assembly_info", {}).get("refseq_category", ""),
           "bp": sum(parsers.contig_lengths(fna).values()), "gc": gc, "n50": n50,
           "fasta": str(fna)}
    meta.write_text(json.dumps(row, indent=1))
    return row
