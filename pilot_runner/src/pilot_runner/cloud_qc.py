"""Cloud side of [qc] remote: run one QC request package and write the result package.

Standard library only, so it runs from a bare checkout in a Claude cloud session:

    python -m pilot_runner.cloud_qc --request <job>.qcreq.tar.gz --inbox <dir> --work <dir> \\
        --diamond diamond --diamond-db algae_ref.dmnd --taxdump taxdump/ \\
        --organelle-subjects organelle_subjects.tsv --busco-dir busco/ --tool-dir <bin> --threads 4

It runs the steps the PC's stage_qc runs, in the same order and with the same arguments
(DIAMOND with the PC's own flags from the request, euk_qc scan-markers on the same lineage
sets, scan-rrna, euk_qc run, euk_qc organelles), using the host screen, contig depths and
rRNA links the PC made. It refuses to run if a database copy differs in size from the PC's,
unless --ignore-fingerprints, and to grade if its euk_qc code is not the PC's (the request
carries a fingerprint of it; --allow-code-mismatch overrides, and the result records both).
A request with reference_lineages ([commands] reference_markers) also gets that marker scan,
passed to euk_qc run as --reference-markers. Writes <job>.qcres.tar.gz, then <job>.qcres.json last.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
import platform
import shutil
import subprocess
import sys
import tarfile
import time
from pathlib import Path

RESULT_MEMBERS = ("diamond.tsv", "markers.out", "rrna.out", "euk_qc", "organelles", "cloud_qc.log",
                  "host_screen.tsv", "host_screen.bins.tsv", "contig_depth.tsv", "rrna_links.out",
                  "reference_markers.out", "eukcc")
# 1: the first package. 2: adds reference_lineages ([commands] reference_markers), which a
# version-1 kit would silently leave out; a PC writes 2 only when it uses them.
PACKAGE_VERSIONS = (1, 2)
REQUEST_MEMBERS = ("bins", "organelle_candidates", "host_screen.tsv", "host_screen.bins.tsv",
                   "contig_depth.tsv", "rrna_links.out", "extra", "job.json")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _fingerprint(path: Path) -> dict:
    if path.is_dir():
        return {f.name: f.stat().st_size for f in sorted(path.iterdir()) if f.is_file()}
    if path.is_file():
        return {path.name: path.stat().st_size}
    return {}


def _extract(request: Path, work: Path) -> dict:
    with tarfile.open(request, "r:gz") as tar:
        members = [m for m in tar.getmembers()
                   if m.name.split("/", 1)[0] in REQUEST_MEMBERS and not m.name.startswith("/")
                   and ".." not in Path(m.name).parts and (m.isfile() or m.isdir())]
        tar.extractall(work, members=members, **({"filter": "data"} if hasattr(tarfile, "data_filter") else {}))
    return json.loads((work / "job.json").read_text(encoding="utf-8"))


class Failed(Exception):
    pass


SKIP_SUFFIXES = (".pyc", ".pyo", ".orig", ".rej", ".bak", ".tmp", ".swp")   # caches, patch and editor leftovers


def code_fingerprint(pkg_dir: Path) -> str:
    """sha256 over every file of a Python package folder: relative path and content, with CRLF
    read as LF (the PC's checkout is CRLF, a cloud clone LF) and caches left out. The PC puts
    euk_qc's in the request; the cloud refuses to grade with different euk_qc code."""
    pkg_dir = Path(pkg_dir)
    h = hashlib.sha256()
    for f in sorted(p for p in pkg_dir.rglob("*") if p.is_file()):
        rel = f.relative_to(pkg_dir).as_posix()
        if "__pycache__" in rel.split("/") or f.suffix in SKIP_SUFFIXES or f.name.startswith((".", "~")):
            continue
        h.update(rel.encode() + b"\0" + f.read_bytes().replace(b"\r\n", b"\n") + b"\0")
    return h.hexdigest()


def lineage_fingerprint(path: Path) -> str:
    """sha256 of what decides a BUSCO lineage folder's scores in euk_qc scan-markers: its marker
    names (hmms/), scores_cutoff and the kept list bacteria_blind.txt, if any. Two copies of
    eukaryota_odb12.2, one with the 71-marker kept list and one without, grade the same bin
    differently with the same code. Line endings and the order of lines do not count.
    '' when the folder is missing."""
    path = Path(path)
    if not path.is_dir():
        return ""
    h = hashlib.sha256()
    hmms = sorted(f.name for f in (path / "hmms").glob("*.hmm")) if (path / "hmms").is_dir() else []
    h.update(("hmms:" + ",".join(hmms) + "\n").encode())
    for name in ("scores_cutoff", "bacteria_blind.txt"):
        f = path / name
        lines = sorted(l.strip() for l in f.read_text(encoding="utf-8", errors="replace").splitlines()
                       if l.strip()) if f.is_file() else []
        h.update((name + ":" + "\n".join(lines) + "\n\0").encode())
    return h.hexdigest()


def package_dir(python: str, name: str, env: dict | None = None) -> Path:
    """Where `python` imports package `name` from (raises OSError if it cannot)."""
    res = subprocess.run([python, "-c", f"import os, {name}; print(os.path.dirname(os.path.abspath({name}.__file__)))"],
                         capture_output=True, text=True, env=env, timeout=120)
    if res.returncode != 0 or not res.stdout.strip():
        raise OSError(f"{python} cannot import {name}: {res.stderr.strip()[-300:]}")
    return Path(res.stdout.strip().splitlines()[-1])


def run(args) -> dict:
    work = Path(args.work)
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    logf = open(work / "cloud_qc.log", "w", encoding="utf-8")

    def call(cmd: list[str], what: str, env: dict | None = None) -> None:
        logf.write("$ " + " ".join(cmd) + "\n")
        logf.flush()
        t0 = time.monotonic()
        try:
            res = subprocess.run(cmd, stdout=logf, stderr=subprocess.STDOUT, cwd=work, env=env)
        except OSError as exc:
            raise Failed(f"{what} could not start: {exc}") from exc
        logf.write(f"[exit {res.returncode} after {time.monotonic() - t0:.1f}s]\n\n")
        logf.flush()
        if res.returncode != 0:
            raise Failed(f"{what} exited with code {res.returncode}")

    spec = _extract(Path(args.request), work)
    if spec.get("package_version") not in PACKAGE_VERSIONS:
        raise Failed(f"unknown request package version {spec.get('package_version')}; update this kit")
    local = {"diamond_db": Path(args.diamond_db), "taxdump": Path(args.taxdump or ""),
             "organelle_subjects": Path(args.organelle_subjects or ""), "lineages": Path(args.lineages or "")}
    for key, want in spec["fingerprints"].items():
        have = _fingerprint(local[key]) if str(local[key]) not in ("", ".") else {}
        # names may differ between the PC and here; sizes may not
        if sorted(want.values()) != sorted(have.values()) and not args.ignore_fingerprints:
            raise Failed(f"{key}: this copy ({have}) is not the PC's ({want})")
    py = args.python or sys.executable
    # Grade with the PC's euk_qc code, or not at all: older code here would grade by older rules
    # and nothing downstream could tell. Requests from a PC before this check carry no fingerprint.
    want = spec.get("euk_qc_code", "")
    have = code_fingerprint(package_dir(py, "euk_qc"))
    spec["_euk_qc_code"] = have
    if want and have != want:
        if not args.allow_code_mismatch:
            raise Failed(f"euk_qc code here ({have[:12]}) is not the PC's ({want[:12]}); install the PC's "
                         "euk_qc, or pass --allow-code-mismatch to grade anyway (recorded in the result)")
        logf.write(f"WARNING: euk_qc code {have[:12]} differs from the PC's {want[:12]} (--allow-code-mismatch)\n")
    for n in list(spec.get("markers_lineages", [])) + list(spec.get("reference_lineages", [])):
        if not (Path(args.busco_dir) / n).is_dir():
            raise Failed(f"marker set {n} is not in --busco-dir {args.busco_dir}")
        want_set = spec.get("lineage_fingerprints", {}).get(n, "")
        if want_set and lineage_fingerprint(Path(args.busco_dir) / n) != want_set and not args.ignore_fingerprints:
            raise Failed(f"marker set {n} here is not the PC's copy (markers, scores_cutoff or the "
                         "bacteria_blind.txt kept list differ)")
    bins_dir, org_dir = work / "bins", work / "organelle_candidates"
    candidates, organelle_files = spec["candidates"], spec["organelle_files"]

    query = work / "candidates.fa"
    with open(query, "wb") as dst:
        for folder, names in ((bins_dir, candidates), (org_dir, organelle_files)):
            for name in names:
                opener = gzip.open if name.endswith(".gz") else open
                with opener(folder / name, "rb") as fh:
                    shutil.copyfileobj(fh, dst)
                dst.write(b"\n")

    dtsv = work / "diamond.tsv"
    vals = {"query": str(query), "diamond_db": str(local["diamond_db"]), "out": str(dtsv),
            "threads": str(args.threads)}
    dargs = list(spec["diamond_args"])
    if "{diamond}" in dargs:      # the PC starts DIAMOND through a wrapper (resman): only what follows it is DIAMOND's
        dargs = dargs[dargs.index("{diamond}") + 1:]
    call([args.diamond] + [a.format(**vals) for a in dargs] + list(args.diamond_extra),
         "DIAMOND")
    evidence = ["--diamond", str(dtsv)]
    extra = work / "extra"
    for key, flag in (("taxdump", "--taxdump"), ("lineages", "--lineages"),
                      ("organelle_subjects", "--organelle-subjects")):
        if key in spec["evidence"]:
            evidence += [flag, str(local[key])]
    if "euk_qc_config" in spec["extra_files"]:
        evidence += ["--config", str(extra / spec["extra_files"]["euk_qc_config"])]
    if spec["hosts"]:
        evidence += ["--host-screen", str(work / "host_screen.tsv"),
                     "--host-kmer-min-containment", str(spec["host_min_containment"]),
                     "--host-kmer-min-hits", str(spec["host_min_hits"])]
    if spec["has_depth"]:
        evidence += ["--depth", str(work / "contig_depth.tsv")]

    qc_out = work / "euk_qc"
    if candidates:
        qargs = list(evidence)
        if spec["markers_lineages"]:
            dst = work / "markers.out"
            call([py, "-m", "euk_qc", "scan-markers", "--bins", str(bins_dir), "--out", str(dst),
                  "--threads", str(args.threads), "--lineage"]
                 + [str(Path(args.busco_dir) / n) for n in spec["markers_lineages"]], "markers")
            qargs += ["--markers", str(dst)]
        if spec["rrna"]:
            dst = work / "rrna.out"
            call([py, "-m", "euk_qc", "scan-rrna", "--bins", str(bins_dir), "--out", str(dst),
                  "--threads", str(args.threads), "--tool-dir", args.tool_dir], "rrna")
            qargs += ["--rrna", str(dst)]
        if spec["has_rrna_links"]:
            qargs += ["--rrna-links", str(work / "rrna_links.out")]
        if spec.get("reference_lineages"):
            dst = work / "reference_markers.out"
            call([py, "-m", "euk_qc", "scan-markers", "--bins", str(bins_dir), "--out", str(dst),
                  "--threads", str(args.threads), "--lineage"]
                 + [str(Path(args.busco_dir) / n) for n in spec["reference_lineages"]], "reference markers")
            qargs += ["--reference-markers", str(dst),
                      "--reference-markers-format", spec.get("reference_markers_format", "busco")]
        if spec["markers_lineages"]:
            fmt = spec["markers_format"]
            if fmt == "generic" and (work / "markers.out" / "lineages.tsv").is_file():
                fmt = "busco"
            qargs += ["--markers-format", fmt]
            if "marker_list" in spec["extra_files"]:
                qargs += ["--marker-list", str(extra / spec["extra_files"]["marker_list"])]
        qargs += _reported_scores(args, spec, work, bins_dir, candidates, call, logf)
        qargs += spec["extra_args"]
        call([py, "-m", "euk_qc", "run", "--bins", str(bins_dir), "--out", str(qc_out)] + qargs, "euk_qc")
    if organelle_files:
        cmd = [py, "-m", "euk_qc", "organelles", "--seqs", str(org_dir), "--out", str(work / "organelles"),
               "--circular-glob", spec["circular_glob"]] + evidence
        if (qc_out / "summary.tsv").is_file():
            cmd += ["--bins-summary", str(qc_out / "summary.tsv")]
        call(cmd, "euk_qc organelles")
    shutil.rmtree(work / "markers.out" / "work", ignore_errors=True)
    shutil.rmtree(work / "reference_markers.out" / "work", ignore_errors=True)
    logf.close()
    return spec


def _bin_stem(name: str) -> str:
    """The bin name euk_qc uses: the file name without its FASTA suffix (and .gz)."""
    if name.endswith(".gz"):
        name = name[:-3]
    for suf in (".fasta", ".fna", ".fa"):
        if name.endswith(suf):
            return name[: -len(suf)]
    return name


def _reported_scores(args, spec, work, bins_dir, candidates, call, logf) -> list[str]:
    """compleasm on a second marker set and EukCC 2, for euk_qc's --reference-markers and
    --eukcc. Both are reported beside the grade and never set it, so a failure here is
    logged and the job goes on without that score."""
    qargs: list[str] = []
    env_path = os.pathsep.join(p for p in (args.euk_tool_dir, os.environ.get("PATH", "")) if p)
    lineage = spec.get("reference_markers") or ""
    if lineage:
        dst = work / "reference_markers.out"
        try:
            if not args.compleasm or not args.reference_library:
                raise Failed("--compleasm and --reference-library are needed for reference_markers")
            for name in candidates:
                call([args.compleasm, "run", "-a", str(bins_dir / name), "-o", str(dst / _bin_stem(name)),
                      "-l", lineage, "-L", args.reference_library, "-t", str(args.threads)],
                     f"compleasm {name}",
                     env={**os.environ, "PATH": os.pathsep.join([str(Path(args.compleasm).parent), env_path])})
            qargs += ["--reference-markers", str(dst),
                      "--reference-markers-format", spec.get("reference_markers_format", "busco")]
        except Failed as exc:
            logf.write(f"reference_markers skipped: {exc}\n\n")
            logf.flush()
    if spec.get("eukcc"):
        dst = work / "eukcc"
        try:
            if not args.eukcc or not args.eukcc_db:
                raise Failed("--eukcc and --eukcc-db are needed for eukcc")
            # --no_merge: score each bin as it is; without it EukCC 2 merges bins it thinks belong together.
            # Its placement step (epa-ng on db_base) needs more than 14 GB of memory.
            call([args.eukcc, "folder", "--out", str(dst), "--threads", str(args.threads),
                  "--db", args.eukcc_db, "--no_merge", str(bins_dir)],
                 "EukCC", env={**os.environ, "PATH": os.pathsep.join([str(Path(args.eukcc).parent), env_path])})
            tables = [str(dst / t) for t in ("eukcc.tsv", "bad_quality.tsv") if (dst / t).is_file()]
            if not tables:
                raise Failed("EukCC wrote no eukcc.tsv")
            qargs += ["--eukcc"] + tables
        except Failed as exc:
            logf.write(f"eukcc skipped: {exc}\n\n")
            logf.flush()
    if lineage:     # compleasm's folder only: a scan-markers table there is still to be read by euk_qc
        _keep_only(work / "reference_markers.out", ("full_table.tsv", "full_table_busco_format.tsv", "summary.txt"))
    _keep_only(work / "eukcc", ("eukcc.tsv", "bad_quality.tsv"))
    return qargs


def _keep_only(folder: Path, names: tuple[str, ...]) -> None:
    """Drop a tool's working files (alignments, proteins) so the result package stays small."""
    if not folder.is_dir():
        return
    for p in sorted(folder.rglob("*"), reverse=True):
        if p.is_file() and p.name not in names:
            p.unlink()
        elif p.is_dir() and not any(p.iterdir()):
            p.rmdir()


PART_UNIT = 1_000_000          # --part-mb counts these


def _split(tar_path: Path, pdir: Path, size: int) -> list[dict]:
    """Cut tar_path into pdir/<name>.partNN of at most size bytes, then remove it."""
    if pdir.exists():
        shutil.rmtree(pdir)
    pdir.mkdir()
    parts = []
    with open(tar_path, "rb") as fh:
        while True:
            data = fh.read(size)
            if not data:
                break
            name = f"{tar_path.name}.part{len(parts):02d}"
            (pdir / name).write_bytes(data)
            parts.append({"name": name, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()})
    tar_path.unlink()
    return parts


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--request", required=True)
    ap.add_argument("--inbox", required=True, help="where to write <job>.qcres.tar.gz and .json")
    ap.add_argument("--work", required=True)
    ap.add_argument("--diamond", default="diamond")
    ap.add_argument("--diamond-db", required=True)
    ap.add_argument("--diamond-extra", nargs="*", default=[], help="added DIAMOND flags, e.g. -b 1")
    ap.add_argument("--taxdump", default="")
    ap.add_argument("--organelle-subjects", default="")
    ap.add_argument("--lineages", default="")
    ap.add_argument("--busco-dir", default="")
    ap.add_argument("--tool-dir", default="")
    ap.add_argument("--python", default="")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--ignore-fingerprints", action="store_true")
    ap.add_argument("--allow-code-mismatch", action="store_true",
                    help="grade even if this euk_qc is not the PC's (the result records both)")
    ap.add_argument("--compleasm", default="", help="compleasm program, for a request's reference_markers")
    ap.add_argument("--reference-library", default="",
                    help="folder holding the reference marker set (e.g. eukaryota_odb12.2/) for compleasm -L")
    ap.add_argument("--eukcc", default="", help="EukCC 2 program, for a request's eukcc")
    ap.add_argument("--eukcc-db", default="", help="unpacked EukCC 2 database folder")
    ap.add_argument("--euk-tool-dir", default="",
                    help="put first on PATH for compleasm and EukCC (miniprot, hmmer, metaeuk, epa-ng, pplacer)")
    ap.add_argument("--part-mb", type=int, default=0,
                    help="split a result tar bigger than this many MB (10^6 bytes) into "
                         "<job>.qcres.parts/ for copying in pieces; 0 = never")
    args = ap.parse_args(argv)
    req = Path(args.request)
    job = req.name.split(".qcreq")[0]
    inbox = Path(args.inbox)
    inbox.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    info = {"job": job, "machine": f"{platform.node()} {os.cpu_count()} cpu", "threads": args.threads,
            "diamond_extra": args.diamond_extra, "started": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
    try:
        spec = run(args)
        info.update(status="ok", request_id=spec["request_id"], euk_qc_code=spec["_euk_qc_code"],
                    euk_qc_code_pc=spec.get("euk_qc_code", ""))
    except (Failed, OSError, ValueError, KeyError, tarfile.TarError) as exc:
        info.update(status="failed", error=f"{type(exc).__name__}: {exc}")
        try:
            info["request_id"] = json.loads((Path(args.work) / "job.json").read_text())["request_id"]
        except (OSError, ValueError, KeyError):
            pass
    info["seconds"] = round(time.monotonic() - t0)
    work = Path(args.work)
    tmp = inbox / f"{job}.qcres.tar.gz.tmp"
    with tarfile.open(tmp, "w:gz") as tar:
        for name in RESULT_MEMBERS:
            if (work / name).exists():
                tar.add(work / name, arcname=name)
    os.replace(tmp, inbox / f"{job}.qcres.tar.gz")
    info["sha256"] = _sha256(inbox / f"{job}.qcres.tar.gz")
    if args.part_mb > 0 and (inbox / f"{job}.qcres.tar.gz").stat().st_size > args.part_mb * PART_UNIT:
        info["parts"] = _split(inbox / f"{job}.qcres.tar.gz", inbox / f"{job}.qcres.parts",
                               args.part_mb * PART_UNIT)
    out = inbox / f"{job}.qcres.json"
    out.with_name(out.name + ".tmp").write_text(json.dumps(info, indent=1), encoding="utf-8")
    os.replace(out.with_name(out.name + ".tmp"), out)
    print(json.dumps(info))
    return 0 if info["status"] == "ok" else 1


if __name__ == "__main__":
    sys.exit(main())
