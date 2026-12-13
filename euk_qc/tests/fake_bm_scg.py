"""Stand-in for `bm-scg scan` (crates/bm-scg-m4): same arguments, same hits table.

A hit is reported wherever a motif listed in the JSON file named by FAKE_SCG_PLAN occurs
in a contig: {"<motif>": {"marker": "m0", "protein": "MKV...", "bits": 120}}.
FAKE_SCG_NO_EMIT=1 behaves like a build without --emit-aa. Each call is appended to
FAKE_SCG_CALLS (JSON lines: cwd and arguments).
"""
import json
import os
import sys
from pathlib import Path

args = sys.argv[1:]
assert args[0] == "scan", args
opts, banks, i = {}, [], 1
while i < len(args):
    a = args[i]
    if a == "--bank":
        banks.append(args[i + 1])
    elif a in ("--fasta", "--out", "--threads", "--min-len", "--emit-aa", "--code"):
        if a == "--emit-aa" and os.environ.get("FAKE_SCG_NO_EMIT"):
            sys.exit("unknown scan arg: --emit-aa")
        opts[a] = args[i + 1]
    else:
        sys.exit(f"unknown scan arg: {a}")
    i += 2
if os.environ.get("FAKE_SCG_CALLS"):
    with open(os.environ["FAKE_SCG_CALLS"], "a") as fh:
        fh.write(json.dumps({"cwd": os.getcwd(), "args": args}) + "\n")

# The real scanner splits a bank spec at its first two colons: check the paths survive that.
profiles = set()
for spec in banks:
    parts = spec.split(":", 2)
    assert parts[0] == "euk" and Path(parts[1]).is_dir(), spec
    for p in Path(parts[1]).iterdir():
        for line in p.read_text().splitlines():
            if line.startswith("NAME"):
                profiles.add(line.split()[1])
    if len(parts) == 3:
        keep = set(Path(parts[2]).read_text().split())
        profiles &= keep

plan = json.loads(Path(os.environ["FAKE_SCG_PLAN"]).read_text())
min_len = int(opts.get("--min-len", 500))
contigs, name = [], None
for line in Path(opts["--fasta"]).read_text().splitlines():
    if line.startswith(">"):
        name = line[1:].split()[0]
        contigs.append([name, ""])
    else:
        contigs[-1][1] += line.strip()
rows = []
for cname, seq in contigs:
    if len(seq) < min_len:
        continue
    for motif, h in plan.items():
        start = seq.find(motif)
        while start >= 0:
            if h["marker"] in profiles:
                rows.append((cname, start, start + len(motif), h))
            start = seq.find(motif, start + 1)
with open(opts["--out"], "w") as fh:
    fh.write("contig\tdna_start\tdna_end\tstrand\tbank\tacc\tname\tbitscore\tgenetic_code\tn_exons\tn_canonical_introns\n")
    for c, s, e, h in rows:
        fh.write(f"{c}\t{s}\t{e}\t+\teuk255\t\t{h['marker']}\t{h.get('bits', 100):.2f}\t1\t2\t1\n")
if "--emit-aa" in opts:
    with open(opts["--emit-aa"], "w") as fh:
        for k, (c, s, e, h) in enumerate(rows):
            fh.write(f">{k}\n{h.get('protein', 'M')}\n")
print(f"[bm-scg scan] contigs={len(contigs)} hits={len(rows)} -> {opts['--out']}", file=sys.stderr)
