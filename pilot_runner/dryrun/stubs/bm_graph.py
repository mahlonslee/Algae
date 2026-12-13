"""Stand-in for bm-graph (the assembler) in the dry run.

It does not assemble. It reads the real FASTQ it is given the way an assembler would:
every pair file must exist, be valid 4-line FASTQ, and the two mates must have the same
number of records with matching names. It stops reading at --max-bases, then writes a
small graph folder and a reads report for the dry-run checks.

DRYRUN_SLOW="assemble:SECONDS" makes it sleep first (for kill and resume tests).
DRYRUN_FAIL_ONCE=<file> makes it fail once if the file does not exist yet (then creates it).
"""
import argparse
import json
import os
import sys
import time
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
ap.add_argument("--threads", type=int)
ap.add_argument("--pairs", required=True)
ap.add_argument("--max-bases", type=int, required=True)
ap.add_argument("--max-ram-gb", type=float)
a = ap.parse_args()

slow = dict(x.split(":") for x in filter(None, os.environ.get("DRYRUN_SLOW", "").split(",")))
if "assemble" in slow:
    time.sleep(float(slow["assemble"]))
once = os.environ.get("DRYRUN_FAIL_ONCE_ASSEMBLE")
if once and not Path(once).exists():
    Path(once).write_text("failed once\n")
    sys.exit("bm-graph (stand-in): injected failure")


def records(path):
    with open(path, encoding="ascii") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            s, p, q = fh.readline().rstrip("\n"), fh.readline(), fh.readline().rstrip("\n")
            if not h.startswith("@") or not p.startswith("+") or len(s) != len(q):
                raise SystemExit(f"bad FASTQ record in {path}: {h.strip()[:60]}")
            yield h[1:].split()[0], len(s)


out = Path(a.out)
if not out.is_dir():
    sys.exit(f"--out {out} does not exist")
report = {"pairs": [], "bases_used": 0}
used = 0
for pair in a.pairs.split(";"):
    f1, f2 = pair.split(",")
    for f in (f1, f2):
        if not Path(f).is_file():
            sys.exit(f"missing read file {f}")
    n = bp = 0
    for (n1, l1), (n2, l2) in zip(records(f1), records(f2), strict=True):
        if n1.rsplit("/", 1)[0] != n2.rsplit("/", 1)[0]:
            sys.exit(f"mates out of step: {n1} vs {n2}")
        n += 1
        bp += l1 + l2
    report["pairs"].append({"r1": f1, "r2": f2, "pairs": n, "bp": bp})
    used += bp
report["bases_used"] = min(used, a.max_bases)
report["bases_offered"] = used
if used == 0:
    sys.exit("no reads")
(out / "graph.gfa").write_text("H\tVN:Z:1.0\nS\t1\tACGT\n")
(out / "reads_report.json").write_text(json.dumps(report, indent=1))
print(f"bm-graph (stand-in): {sum(p['pairs'] for p in report['pairs'])} pairs, {used} bp offered")
