"""Command line: `host_filter build | info | screen`.

    python -m host_filter build --fasta coral_genome.fna.gz --name acropora --out acropora.hsk --threads 24
    python -m host_filter screen --contigs bins\\ --sketch human.hsk acropora.hsk --out host_screen.tsv

Run any command with --help for its options. Works the same in PowerShell, cmd
and Linux shells; paths may contain spaces.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

from . import __version__
from .screen import (DEFAULT_MIN_CONTAINMENT, DEFAULT_MIN_HITS, bin_summary, find_fasta,
                     screen, write_table)
from .sketch import DEFAULT_K, DEFAULT_SCALED, Sketch, build, read_fasta_records


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="host_filter", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"host_filter {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    b = sub.add_parser("build", help="sketch a host reference genome")
    b.add_argument("--fasta", nargs="+", required=True, help="host genome FASTA file(s), gzipped or not")
    b.add_argument("--name", required=True, help="short host name used in reports, e.g. acropora")
    b.add_argument("--out", required=True, help="sketch file to write (.hsk)")
    b.add_argument("--k", type=int, default=DEFAULT_K, help=f"k-mer length (default {DEFAULT_K})")
    b.add_argument("--scaled", type=int, default=DEFAULT_SCALED,
                   help=f"keep about 1 k-mer in this many (default {DEFAULT_SCALED})")
    b.add_argument("--threads", type=int, default=1)
    b.add_argument("--exclude", help="file listing sequence ids of the reference to leave out "
                                     "(for example symbiont contigs inside a coral assembly)")

    b.add_argument("--subtract", nargs="+", default=[],
                   help="sketch(es) of algae whose k-mers are left out of the host sketch (the "
                        "conserved rRNA genes that plants and green algae share)")

    i = sub.add_parser("info", help="describe sketch files")
    i.add_argument("sketch", nargs="+")

    s = sub.add_parser("screen", help="find host contigs in bins or an assembly")
    s.add_argument("--contigs", nargs="+", required=True, help="FASTA files or folders of them (one file per bin)")
    s.add_argument("--sketch", nargs="+", required=True, help="host sketch file(s) from build")
    s.add_argument("--out", required=True, help="per-contig TSV to write; a per-bin TSV is written next to it")
    s.add_argument("--threads", type=int, default=1)
    s.add_argument("--min-containment", type=float, default=DEFAULT_MIN_CONTAINMENT,
                   help=f"share of a contig's sampled k-mers in one host (default {DEFAULT_MIN_CONTAINMENT})")
    s.add_argument("--min-hits", type=int, default=DEFAULT_MIN_HITS,
                   help=f"sampled k-mers that must be in that host (default {DEFAULT_MIN_HITS})")
    s.add_argument("--clean-dir", help="also write each input file without its host contigs here, "
                                       "plus <name>.host.fa with the host contigs")
    return ap


def _progress(bp, n):
    print(f"\r  {bp / 1e6:,.0f} Mb read, {n:,} hashes", end="", file=sys.stderr, flush=True)


def cmd_build(args) -> int:
    exclude = None
    if args.exclude:
        # utf-8-sig: a list saved by Windows PowerShell 5.1 or Notepad starts with a BOM,
        # which would otherwise stick to the first id so that it matched nothing.
        exclude = {l.split()[0] for l in Path(args.exclude).read_text(encoding="utf-8-sig").splitlines()
                   if l.strip() and not l.startswith("#")}
    sk = build(args.fasta, args.name, k=args.k, scaled=args.scaled, threads=args.threads,
               exclude=exclude, progress=_progress, subtract=[Sketch.read(p) for p in args.subtract])
    print(file=sys.stderr)
    missing = sk.meta.get("exclude_not_found", 0)
    if missing:
        examples = ", ".join(sk.meta["exclude_not_found_examples"])
        more = ", ..." if missing > len(sk.meta["exclude_not_found_examples"]) else ""
        print(f"WARNING: {missing:,} of {sk.meta['exclude_ids']:,} ids in {args.exclude} name no sequence "
              f"of the reference ({examples}{more}). The exclude list must name contigs of the host "
              "reference, not contigs of a sample.", file=sys.stderr)
        if missing == sk.meta["exclude_ids"]:
            print("no id in the exclude list was found in the reference; no sketch written", file=sys.stderr)
            return 2
    if not len(sk):
        print("no k-mers kept: is the FASTA empty or not DNA?", file=sys.stderr)
        return 2
    sk.write(args.out)
    m = sk.meta
    print(f"{args.out}: {sk.name}, {m['sequences']:,} sequences, {m['bp'] / 1e6:,.1f} Mb, "
          f"{len(sk):,} hashes (k={sk.k}, scaled={sk.scaled}), {m['seconds']} s")
    if m.get("excluded_sequences"):
        print(f"  left out {m['excluded_sequences']:,} sequences ({m['excluded_bp'] / 1e6:,.1f} Mb)")
    if m.get("subtracted"):
        print(f"  left out {m['subtracted_hashes']:,} hashes shared with {', '.join(m['subtracted'])}")
    return 0


def cmd_info(args) -> int:
    for p in args.sketch:
        sk = Sketch.read(p)
        print(json.dumps({"file": p, "name": sk.name, "k": sk.k, "scaled": sk.scaled, "hashes": len(sk),
                          **sk.meta}, indent=2))
    return 0


def clean_plan(files, cd: Path) -> list:
    """(input, kept output, host output) per input. Checked before any work: no output may
    be an input, and no two outputs may be the same file (case-insensitively, as on Windows)."""
    cd.mkdir(parents=True, exist_ok=True)
    inputs = {os.path.normcase(str(f.resolve())) for f in files}
    seen: dict = {}
    plan = []
    for f in files:
        if cd.resolve() == f.parent.resolve():
            raise ValueError(f"--clean-dir {cd} holds the input {f.name}; choose another folder")
        name = f.name[:-3] if f.name.lower().endswith(".gz") else f.name
        stem = name.rsplit(".", 1)[0]
        outs = (cd / name, cd / f"{stem}.host.fa")
        for o in outs:
            key = os.path.normcase(str(o.resolve())).casefold()
            if key in seen:
                raise ValueError(f"{seen[key]} and {f} would both write {o}; rename one of them")
            if os.path.normcase(str(o.resolve())) in inputs:
                raise ValueError(f"{o} is also an input; choose another --clean-dir")
            seen[key] = f
        plan.append((f, *outs))
    return plan


def write_clean(f: Path, kept: Path, dropped: Path, host: set) -> None:
    """Write through temporary files, so an error never leaves a half-written output."""
    keep_tmp, drop_tmp = kept.with_name(kept.name + ".tmp"), dropped.with_name(dropped.name + ".tmp")
    try:
        wrote_drop = False
        with open(keep_tmp, "wb") as keep, open(drop_tmp, "wb") as drop:
            for cid, header, seq in read_fasta_records(f):
                dst = drop if cid in host else keep
                wrote_drop |= cid in host
                dst.write(b">" + header + b"\n")
                for j in range(0, len(seq), 80):
                    dst.write(seq[j:j + 80] + b"\n")
        keep_tmp.replace(kept)
        if wrote_drop:
            drop_tmp.replace(dropped)
        else:
            drop_tmp.unlink()
            if dropped.exists():
                dropped.unlink()        # left from an earlier run
    except BaseException:
        for t in (keep_tmp, drop_tmp):
            if t.exists():
                t.unlink()
        raise


def cmd_screen(args) -> int:
    files = find_fasta(args.contigs)
    if not files:
        print("no FASTA files found", file=sys.stderr)
        return 2
    plan = clean_plan(files, Path(args.clean_dir)) if args.clean_dir else []
    sketches = [Sketch.read(p) for p in args.sketch]
    results = screen(files, sketches, threads=args.threads, min_containment=args.min_containment,
                     min_hits=args.min_hits)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    write_table(out, results)
    bins = bin_summary(results)
    bins_path = out.with_name(out.stem + ".bins.tsv")
    cols = ["bin", "contigs", "bp", "host_contigs", "host_bp", "host_fraction", "top_host"]
    with open(bins_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in bins:
            fh.write("\t".join(str(row[c]) for c in cols) + "\n")
    host = {r.contig for r in results if r.call == "host"}
    total_bp = sum(r.length for r in results)
    host_bp = sum(r.length for r in results if r.call == "host")
    print(f"{len(results):,} contigs, {total_bp / 1e6:,.2f} Mb screened against "
          f"{', '.join(s.name for s in sketches)}: {len(host):,} host contigs, {host_bp / 1e6:,.2f} Mb")
    for row in bins:
        if row["host_contigs"]:
            print(f"  {row['bin']}\t{row['host_fraction']:.1%} host ({row['top_host']})")
    if args.clean_dir:
        for f, kept, dropped in plan:
            write_clean(f, kept, dropped, host)
    return 0


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.cmd == "build":
            return cmd_build(args)
        if args.cmd == "info":
            return cmd_info(args)
        return cmd_screen(args)
    except (ValueError, OSError) as exc:
        print(f"host_filter: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
