"""Fingerprint a bm-graph output folder, and compare two fingerprints.

    python cross_os/fingerprint.py make GRAPH_DIR OUT.json [--ref ref.fa] [--label linux]
    python cross_os/fingerprint.py compare A.json B.json

`make` records, for every file bm-graph wrote: its size, its SHA-256 as written, and its SHA-256
with Windows line ends (CRLF) turned into LF, so a difference that is only line ends is told
apart from a real one. It also records what the assembly is: contig count, total length, N50,
the largest contig, and, given the reference, how much of it the contigs cover exactly.

`compare` exits 0 when every file is identical (byte for byte, or apart from line ends), and 1
with a per-file list otherwise. Assembly statistics are printed side by side either way.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
from pathlib import Path

COMP = bytes.maketrans(b"ACGT", b"TGCA")
SKIP: set[str] = set()   # files allowed to differ (none: every output is deterministic)


def read_fasta(path: Path) -> list[bytes]:
    seqs, cur = [], []
    for line in path.read_bytes().splitlines():
        if line.startswith(b">"):
            if cur:
                seqs.append(b"".join(cur))
            cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append(b"".join(cur))
    return seqs


def n50(lengths: list[int]) -> int:
    half, run = sum(lengths) / 2, 0
    for x in sorted(lengths, reverse=True):
        run += x
        if run >= half:
            return x
    return 0


def make(a) -> int:
    graph = Path(a.graph)
    files = {}
    for p in sorted(graph.rglob("*")):
        if p.is_file():
            raw = p.read_bytes()
            files[p.relative_to(graph).as_posix()] = {
                "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
                "sha256_lf": hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest(),
                "crlf": raw.count(b"\r\n")}
    contigs = read_fasta(graph / "contigs.fa") if (graph / "contigs.fa").is_file() else []
    lengths = [len(c) for c in contigs]
    stats = {"contigs": len(contigs), "total_bp": sum(lengths), "n50": n50(lengths),
             "largest": max(lengths, default=0)}
    if a.ref:
        refs = read_fasta(Path(a.ref))
        both = [r for g in refs for r in (g, g.translate(COMP)[::-1])]
        exact = [c for c in contigs if any(c in r for r in both)]
        stats.update(ref_bp=sum(len(r) for r in refs), contigs_exact_in_ref=len(exact),
                     bp_exact_in_ref=sum(len(c) for c in exact))
    out = {"label": a.label or platform.system().lower(), "system": platform.platform(),
           "machine": platform.machine(), "files": files, "stats": stats}
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(stats))
    return 0


def compare(a) -> int:
    x, y = (json.loads(Path(p).read_text(encoding="utf-8")) for p in (a.a, a.b))
    print(f"{x['label']}: {x['system']}\n{y['label']}: {y['system']}\n")
    keys = sorted(set(x["stats"]) | set(y["stats"]))
    for k in keys:
        va, vb = x["stats"].get(k), y["stats"].get(k)
        print(f"  {k:22} {va!s:>12} {vb!s:>12} {'' if va == vb else '  <-- differs'}")
    print()
    bad = 0
    for name in sorted(set(x["files"]) | set(y["files"])):
        fa, fb = x["files"].get(name), y["files"].get(name)
        if fa is None or fb is None:
            verdict = f"only in {x['label'] if fb is None else y['label']}"
        elif fa["sha256"] == fb["sha256"]:
            verdict = "identical"
        elif fa["sha256_lf"] == fb["sha256_lf"]:
            verdict = "identical apart from line ends"
        else:
            verdict = f"DIFFERENT ({fa['bytes']} vs {fb['bytes']} bytes)"
        required = name not in SKIP
        if required and not verdict.startswith("identical"):
            bad += 1
        print(f"  {name:28} {verdict}{'' if required else '  (not required to match)'}")
    print(f"\n{'SAME ASSEMBLY on both systems' if not bad else f'{bad} file(s) differ'}")
    return 1 if bad else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("make")
    p.add_argument("graph")
    p.add_argument("out")
    p.add_argument("--ref")
    p.add_argument("--label")
    p = sub.add_parser("compare")
    p.add_argument("a")
    p.add_argument("b")
    a = ap.parse_args(argv)
    return make(a) if a.cmd == "make" else compare(a)


if __name__ == "__main__":
    sys.exit(main())
