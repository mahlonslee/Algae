"""research-register command line.

  seed     --bins pilot_bins.tsv --run LABEL      record the pipeline's first assessment
  add      --job J --bin B --source S [...]       append one piece of evidence
  show     --job J --bin B                        print a bin's history and verdict
  seen     QUERY_ID [--method M]                  was this query run before? (exit 0 yes, 1 no)
  verdicts [--verdict V]                          print the current verdict table
"""
from __future__ import annotations

import argparse
import json
import os
import sys

from .register import Register, SOURCES, VERDICTS, seed_from_pilot

DEFAULT_ROOT = os.environ.get("RESEARCH_REGISTER", r"D:\Algae_Data\register")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="research-register", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--root", default=DEFAULT_ROOT, help=f"register folder (default {DEFAULT_ROOT})")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("seed")
    s.add_argument("--bins", required=True)
    s.add_argument("--run", required=True, help="label of the pilot run, e.g. pilot-2026-12-17")

    a = sub.add_parser("add")
    a.add_argument("--job", required=True)
    a.add_argument("--bin", required=True)
    a.add_argument("--source", required=True, choices=SOURCES)
    a.add_argument("--method", default="")
    a.add_argument("--query-id", default="", help="e.g. MGDB protein id hash#length")
    a.add_argument("--target", default="", help="best hit / reference accession")
    a.add_argument("--result", default="")
    a.add_argument("--value", default="", help="main number, e.g. identity %%")
    a.add_argument("--verdict", default="", choices=("",) + VERDICTS)
    a.add_argument("--reason", default="")
    a.add_argument("--raw-json", default="", help="file with the raw result to freeze in raw/<source>/")
    a.add_argument("--by", default="", help="who recorded it (Claude, ChatGPT, Dan)")
    a.add_argument("--seq-type", default="", choices=("", "aa", "nt"), help="identity measured on aa or nt (required with a marker/MGDB value)")
    a.add_argument("--aln-len", default="", help="aligned length")
    a.add_argument("--qcov", default="", help="%% of query covered")
    a.add_argument("--scov", default="", help="%% of subject covered")
    a.add_argument("--independence-key", default="", help="rows with the same key count as one observation")

    sh = sub.add_parser("show")
    sh.add_argument("--job", required=True)
    sh.add_argument("--bin", required=True)

    se = sub.add_parser("seen")
    se.add_argument("query_id")
    se.add_argument("--method")

    v = sub.add_parser("verdicts")
    v.add_argument("--verdict", choices=VERDICTS)

    args = p.parse_args(argv)
    reg = Register(args.root)

    if args.cmd == "seed":
        n = seed_from_pilot(reg, args.bins, args.run)
        print(f"seeded {n} bins from {args.bins} into {reg.evidence_path}")
    elif args.cmd == "add":
        raw = ""
        if args.raw_json:
            with open(args.raw_json, encoding="utf-8") as f:
                text = f.read()
            try:
                payload = json.loads(text)
            except ValueError:
                payload = text
            raw = reg.freeze_raw(args.source, args.job, args.bin, payload, args.query_id or args.method)
        try:
            row = reg.add(job=args.job, bin=args.bin, source=args.source, method=args.method,
                          query_id=args.query_id, target=args.target, result=args.result,
                          value=args.value, verdict_after=args.verdict, reason=args.reason,
                          raw_path=raw, recorded_by=args.by, seq_type=args.seq_type,
                          aln_len=args.aln_len, qcov=args.qcov, scov=args.scov,
                          independence_key=args.independence_key)
        except ValueError as e:
            print(f"error: {e}", file=sys.stderr)
            return 2
        print(f"{row['entry_id']} recorded" + (f"; raw saved to {raw}" if raw else ""))
    elif args.cmd == "show":
        h = reg.history(args.job, args.bin)
        if not h:
            print("no entries")
            return 1
        for e in h:
            line = f"{e['entry_id']} {e['recorded_utc']} [{e['source']}{':' + e['method'] if e['method'] else ''}]"
            if e["query_id"]:
                line += f" query={e['query_id']}"
            if e["target"]:
                line += f" target={e['target']}"
            if e["value"]:
                line += f" value={e['value']}{(' ' + e['seq_type']) if e.get('seq_type') else ''}"
            for k in ("aln_len", "qcov", "scov", "independence_key"):
                if e.get(k):
                    line += f" {k}={e[k]}"
            print(line)
            if e["result"]:
                print("    " + e["result"])
            if e["verdict_after"]:
                print(f"    -> {e['verdict_after']}: {e['reason']}")
            elif e["reason"]:
                print(f"    note: {e['reason']}")
    elif args.cmd == "seen":
        hits = reg.seen(args.query_id, args.method)
        for e in hits:
            print(f"{e['entry_id']} {e['recorded_utc']} {e['job']} {e['bin']} {e['method']} {e['result']}")
        return 0 if hits else 1
    elif args.cmd == "verdicts":
        rows = reg.rebuild_verdicts()
        print("job\tbin\tverdict\tsince_utc\tn_entries\treason")
        for r in rows:
            if args.verdict and r["verdict"] != args.verdict:
                continue
            print(f"{r['job']}\t{r['bin']}\t{r['verdict']}\t{r['since_utc']}\t{r['n_entries']}\t{r['reason']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
