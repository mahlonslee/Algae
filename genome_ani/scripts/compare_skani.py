"""Compare genome_ani with skani on synthetic genome pairs of known divergence.

Linux or macOS with skani on PATH (skani has no Windows build). Writes a TSV and
prints a table. Each reference is a random genome with interspersed repeats (a
family of 3 kb elements at 85-95% identity making up `--repeats` of it) and a GC
content of 45%; each query is the reference mutated at rate d, with 0 or 15% of
the events being 1-3 bp insertions or deletions, then cut into contigs of 2-40 kb.
Partial queries keep only part of the reference and fill the rest with unrelated
sequence. Block queries alternate 20 kb stretches at two rates, like conserved
genes and fast-evolving intergenic DNA.

    python scripts/compare_skani.py --out compare.tsv
"""

from __future__ import annotations

import argparse
import random
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from genome_ani.db import Database, build_index, sketch_dir  # noqa: E402
from genome_ani.kmers import sketch_fasta  # noqa: E402
from genome_ani.search import compare, sketch_bin  # noqa: E402


def rand(rng, n, gc=0.45):
    w = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choices("ACGT", weights=w, k=n))


def mutate(rng, s, d, indel):
    out, i = [], 0
    while i < len(s):
        if rng.random() < d:
            r = rng.random()
            if r < indel / 2:
                i += rng.randint(1, 3)
                continue
            if r < indel:
                out.append(rand(rng, rng.randint(1, 3)))
            out.append(rng.choice([c for c in "ACGT" if c != s[i]]))
        else:
            out.append(s[i])
        i += 1
    return "".join(out)


def genome(rng, n, repeats):
    elem = rand(rng, 3000)
    parts, total = [], 0
    while total < n:
        if rng.random() < repeats:
            p = mutate(rng, elem, rng.uniform(0.05, 0.15), 0.1)
        else:
            p = rand(rng, rng.randint(2000, 8000))
        parts.append(p)
        total += len(p)
    return "".join(parts)[:n]


def write(path, seq, lo, hi, rng):
    with open(path, "w") as fh:
        i = j = 0
        while i < len(seq):
            n = rng.randint(lo, hi)
            fh.write(f">c{j}\n{seq[i:i + n]}\n")
            i += n
            j += 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--size", type=int, default=4_000_000)
    ap.add_argument("--repeats", type=float, default=0.2)
    ap.add_argument("--out", type=Path, default=Path("compare_skani.tsv"))
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    tmp = Path(tempfile.mkdtemp())
    ref = genome(rng, a.size, a.repeats)
    write(tmp / "ref.fa", ref, 100_000, 1_000_000, rng)
    cases = []
    for indel in (0.0, 0.15):
        for d in (0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.15):
            cases.append((f"d{d}_indel{indel}", d, indel, 1.0))
    for frac in (0.15, 0.25, 0.35, 0.6):
        cases.append((f"part{frac}_d0.02", 0.02, 0.15, frac))
    # uneven divergence: alternating 20 kb blocks at two rates (conserved and fast regions)
    for lo, hi in ((0.01, 0.09), (0.02, 0.08), (0.005, 0.12), (0.01, 0.06)):
        cases.append((f"blocks{lo}/{hi}", (lo, hi), 0.15, 1.0))
    db = tmp / "db"
    sketch_dir(db).mkdir(parents=True)
    sketch_fasta(tmp / "ref.fa", "ref").write(sketch_dir(db) / "ref.gsk")
    build_index(db)
    rows = []
    with Database(db) as dbo:
        for name, d, indel, frac in cases:
            keep = int(len(ref) * frac)
            if isinstance(d, tuple):
                q = "".join(mutate(rng, ref[i:i + 20_000], d[(i // 20_000) % 2], indel)
                            for i in range(0, len(ref), 20_000))
                d = f"{d[0]}/{d[1]} (mean {(d[0] + d[1]) / 2:g})"
            else:
                q = mutate(rng, ref[:keep], d, indel) + (rand(rng, len(ref) - keep) if frac < 1 else "")
            fn = tmp / (name.replace("/", "_") + ".fa")
            write(fn, q, 2000, 40_000, rng)
            r = compare(sketch_bin(fn, dbo.k, dbo.scaled), dbo)
            sk = subprocess.run(["skani", "dist", str(tmp / "ref.fa"), str(fn)],
                                capture_output=True, text=True, check=True).stdout.splitlines()
            s_ani = s_afq = ""
            if len(sk) > 1:
                f = sk[1].split("\t")
                s_ani, s_afq = f[2], f[4]
            rows.append({"case": name, "divergence": d, "indel_share": indel, "shared_fraction": frac,
                         "genome_ani": f"{r.best.ani:.2f}" if r.best and r.best.ani else "",
                         "genome_ani_af": f"{r.best.af_query:.1f}" if r.best else "",
                         "genome_ani_call": r.call, "skani_ani": s_ani, "skani_af_query": s_afq})
    cols = list(rows[0])
    with open(a.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    for r in rows:
        print("\t".join(str(r[c]) for c in cols))


if __name__ == "__main__":
    main()
