"""Command line.

    python -m control_xcheck check-tools
    python -m control_xcheck run --out xc_out                      # the references only (self-test)
    python -m control_xcheck run --out xc_out --bins batch0_bins.tar.gz
    python -m control_xcheck pack --results D:\\Algae_Data\\pilot\\results --out batch0_bins.tar.gz   # on the PC
"""

from __future__ import annotations

import argparse
import os
import random
import sys
import tarfile
from pathlib import Path

from . import __version__, parsers, pipeline, tools
from .controls import CONTROLS

STEPS = ["skani", "tiara", "compleasm", "eukcc"]
ECOLI = {"label": "Escherichia_coli_K12", "taxon": "562", "accession": "GCF_000005845.2"}


# --------------------------------------------------------------------------- inputs

def _safe_extract(tar: Path, dest: Path) -> None:
    """Extract a bins archive, refusing absolute paths, '..' and links."""
    dest.mkdir(parents=True, exist_ok=True)
    root = dest.resolve()
    with tarfile.open(tar) as tf:
        for m in tf.getmembers():
            target = (dest / m.name).resolve()
            if not (m.isfile() or m.isdir()) or (root not in target.parents and target != root):
                raise SystemExit(f"refusing archive member {m.name!r}")
        tf.extractall(dest)


def find_inputs(bins: Path, jobs: list[str]) -> dict[str, dict]:
    """{job: {"bins": [fasta], "qc": summary.tsv or None}} from a folder laid out as `pack` writes:
    <job>/bins/*.fa and <job>/euk_qc_summary.tsv."""
    out = {}
    for job in jobs:
        d = bins / job
        if not d.is_dir():
            continue
        fas = sorted(p for p in (d / "bins").glob("*") if p.is_file() and parsers.is_fasta(p))
        qc = d / "euk_qc_summary.tsv"
        out[job] = {"bins": fas, "qc": qc if qc.is_file() else None}
    return out


def make_spiked(ref: Path, contaminant: Path, pct: float, out: Path, seed: int = 1) -> Path:
    """The reference cut into 50 kb contigs, plus enough 20 kb pieces of `contaminant` to be `pct`% of
    the result: a stand-in bin with known bacterial contamination, for the self-test."""
    if out.is_file():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)

    def seqs(path):
        name, buf = None, []
        with parsers._open(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    if name:
                        yield name, "".join(buf)
                    name, buf = line[1:].split(None, 1)[0], []
                else:
                    buf.append(line.strip())
        if name:
            yield name, "".join(buf)

    rnd = random.Random(seed)
    tmp = out.with_suffix(".tmp")
    total = 0
    with open(tmp, "w") as fh:
        for name, s in seqs(ref):
            for i in range(0, len(s), 50_000):
                piece = s[i:i + 50_000]
                if len(piece) >= 1000:
                    fh.write(f">{name}_{i // 50_000}\n{piece}\n")
                    total += len(piece)
        want = total * pct / (100 - pct)
        cont = [s for _, s in seqs(contaminant) if len(s) >= 1000]
        if not cont:
            raise SystemExit(f"{contaminant}: no sequence of 1 kb or more to mix in")
        got = n_spike = 0
        while got < want:
            s = rnd.choice(cont)
            size = int(max(1000, min(20_000, want - got)))
            i = rnd.randrange(0, max(1, len(s) - size))
            piece = s[i:i + size]
            fh.write(f">spike_{n_spike}\n{piece}\n")
            n_spike += 1
            got += len(piece)
    tmp.replace(out)
    return out


# --------------------------------------------------------------------------- commands

def cmd_check_tools(a) -> int:
    ok = True
    for name in ["datasets", "skani", "tiara", "compleasm", "eukcc"]:
        found = tools.have(name)
        ok &= found
        print(f"{name:10s} {'ok: ' + ' '.join(tools.tool(name)) if found else 'MISSING'}")
    db = os.environ.get("EUKCC2_DB", "")
    print(f"EUKCC2_DB  {db or 'not set'}{'' if not db or Path(db).is_dir() else ' (missing)'}")
    return 0 if ok else 1


def cmd_run(a) -> int:
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    jobs = a.jobs or list(CONTROLS)
    steps = set(a.steps.split(",")) if a.steps else set(STEPS)
    notes = []
    db = os.environ.get("EUKCC2_DB", "")
    if "eukcc" in steps and not (db and Path(db).is_dir()):
        steps.discard("eukcc")
        notes.append("EukCC was not run: no database (EUKCC2_DB unset or missing). Its rows are MISSING "
                     "and the independent tier is left blank.")
        print(notes[-1], file=sys.stderr)
    inputs: dict[str, dict] = {}
    if a.bins:
        src = Path(a.bins)
        if src.is_file():
            _safe_extract(src, out / "input")
            src = out / "input"
        inputs = find_inputs(src, jobs)
        missing = [j for j in jobs if j not in inputs]
        if missing:
            print("no bins for: " + ", ".join(missing), file=sys.stderr)
        if not inputs:
            print(f"no <job>/bins/ folder for any of {', '.join(jobs)} in {src}", file=sys.stderr)
            return 2

    ref_rows, bin_rows, check_rows, targets = [], [], [], {}
    for job in jobs:
        if a.bins and job not in inputs:
            # a requested control with no bins in the archive is a failed control, not a skip
            targets[job] = ""
            check_rows.append({"job": job, "bin": "", "check": "control's alga recovered", "euk_qc": "",
                               "independent": "no bins in the input", "result": pipeline.DISAGREE, "note": ""})
            continue
        ctrl = CONTROLS[job]
        refs: dict[str, dict] = {}
        for ref in ctrl["refs"]:
            meta = tools.fetch_reference(ref, out / "refs")
            prof = pipeline.profile(Path(meta["fasta"]), out / "refs" / ref["label"], ctrl, [], a.threads,
                                    steps - {"skani"}, a.timeout_h)
            refs[ref["label"]] = {"meta": meta, "profile": prof}
            lin = ctrl["grade_lineage"]
            c, d = pipeline.compleasm_values(prof, lin)
            ec, ed = pipeline.compleasm_values(prof, "eukaryota")
            ref_rows.append({"job": job, **{k: meta[k] for k in ("label", "accession", "organism", "strain", "level", "bp", "gc", "n50")},
                             "eukaryota_C": ec, "eukaryota_D": ed, "clade": lin, "clade_C": c, "clade_D": d,
                             **{f"eukcc_{k}": v for k, v in (prof.get("eukcc") or {}).items()},
                             **(prof.get("tiara") or {})})
        ref_fastas = [Path(r["meta"]["fasta"]) for r in refs.values()]

        bins = list(inputs.get(job, {}).get("bins", []))
        qc = parsers.read_euk_qc_summary(inputs[job]["qc"]) if inputs.get(job, {}).get("qc") else {}
        if a.spike and job == a.spike_job:
            eco = tools.fetch_reference(ECOLI, out / "refs")
            first = ref_fastas[0]
            bins.append(make_spiked(first, Path(eco["fasta"]), a.spike, out / "selftest" / job /
                                    f"{refs[ctrl['refs'][0]['label']]['meta']['label']}_plus{a.spike:g}pct_Ecoli.fa"))
        rows = []
        for fa in bins:
            name = parsers.stem(fa)
            prof = pipeline.profile(fa, out / "bins" / job / name, ctrl, ref_fastas, a.threads, steps, a.timeout_h)
            rows.append(pipeline.bin_row(job, ctrl, name, prof, refs, qc.get(name)))
        bin_rows += rows
        t = pipeline.pick_target(rows)
        if t:
            targets[job] = t["bin"]
        elif rows:
            targets[job] = ""
            check_rows.append({"job": job, "bin": "", "check": "control's alga recovered", "euk_qc": "",
                               "independent": f"no bin of {len(rows)} matches the published genome",
                               "result": pipeline.DISAGREE, "note": "skani found no bin of the expected species"})
        for r in rows:
            r["target"] = "yes" if t and r["bin"] == t["bin"] else ""
            check_rows += pipeline.checks(r, ctrl)

    pipeline.write_tsv(out / "xcheck_refs.tsv", ref_rows)
    if bin_rows:
        pipeline.write_tsv(out / "xcheck_bins.tsv", bin_rows)
    if check_rows:
        pipeline.write_tsv(out / "xcheck_checks.tsv", check_rows)
    md = pipeline.report_md(ref_rows, bin_rows, check_rows, targets, notes)
    (out / "xcheck_report.md").write_text(md)
    print(md)
    bad = any(c["result"] == pipeline.DISAGREE and targets.get(c["job"]) == c["bin"] for c in check_rows)
    return 1 if bad else 0


def cmd_pack(a) -> int:
    """On the PC: put each control's big bins and euk_qc's summary in one archive to upload."""
    root = Path(a.results)
    jobs = a.jobs or list(CONTROLS)
    dest = Path(a.out)
    n_files = 0
    with tarfile.open(dest, "w:gz") as tf:
        for job in jobs:
            jd = root / job
            kept = next((p for p in (jd / "bins" / "kept_bins", jd / "bin" / "kept_bins") if p.is_dir()), None)
            if kept is None:
                print(f"{job}: no kept_bins under {jd}", file=sys.stderr)
                continue
            qc_path = jd / "qc" / "euk_qc" / "summary.tsv"
            qc_path = qc_path if qc_path.is_file() else None
            qc = parsers.read_euk_qc_summary(qc_path) if qc_path else {}
            picked = []
            for fa in sorted(p for p in kept.iterdir() if p.is_file() and parsers.is_fasta(p)):
                name = parsers.stem(fa)
                row = qc.get(name)
                if row is not None and row.get("tier") == "rejected" and not a.include_rejected:
                    continue
                bp = int(float(row["input_bp"])) if row and row.get("input_bp") else \
                    sum(parsers.contig_lengths(fa).values())
                if bp < a.min_mb * 1e6:
                    continue
                picked.append(fa)
            for fa in picked:
                tf.add(fa, f"{job}/bins/{fa.name}")
                n_files += 1
            if qc_path:
                tf.add(qc_path, f"{job}/euk_qc_summary.tsv")
            print(f"{job}: {len(picked)} bins of {a.min_mb:g} Mb or more" + ("" if qc_path else " (no euk_qc summary.tsv)"))
    print(f"wrote {dest} ({dest.stat().st_size / 1e6:.1f} MB, {n_files} bins)")
    return 0 if n_files else 2


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="control_xcheck", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    sub.add_parser("check-tools", help="list the tools found").set_defaults(func=cmd_check_tools)

    r = sub.add_parser("run", help="profile the references and the bins, compare, write the report")
    r.add_argument("--out", required=True)
    r.add_argument("--bins", help="a folder or .tar.gz laid out as `pack` writes; omit to profile the references only")
    r.add_argument("--jobs", nargs="*", choices=list(CONTROLS), help="controls to check (default: all)")
    r.add_argument("--threads", type=int, default=4)
    r.add_argument("--steps", help=f"comma-separated subset of {','.join(STEPS)}")
    r.add_argument("--timeout-h", type=float, default=None, help="per tool run")
    r.add_argument("--spike", type=float, default=0.0,
                   help="self-test: also check the first reference with this %% of E. coli mixed in")
    r.add_argument("--spike-job", default="SRR37784535")
    r.set_defaults(func=cmd_run)

    k = sub.add_parser("pack", help="on the PC: archive the controls' bins and euk_qc summaries for upload")
    k.add_argument("--results", required=True, help="the pilot's results folder, e.g. D:\\Algae_Data\\pilot\\results")
    k.add_argument("--out", required=True, help="the .tar.gz to write")
    k.add_argument("--jobs", nargs="*", choices=list(CONTROLS))
    k.add_argument("--min-mb", type=float, default=5.0, help="leave out bins smaller than this (default 5)")
    k.add_argument("--include-rejected", action="store_true")
    k.set_defaults(func=cmd_pack)

    a = p.parse_args(argv)
    return a.func(a)
