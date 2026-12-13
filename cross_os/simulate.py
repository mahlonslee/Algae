"""Write a small, fully reproducible paired-end read set for comparing builds of bm-graph.

Three made-up genomes at different depths (40x, 15x, 6x), which share one 3 kb repeat. Base
qualities vary along each read as on a real Illumina run (four levels, worse toward the 3' end),
and errors follow them (about 1% overall), so the assembler's quality-aware error correction is
exercised too. The generator is a fixed linear congruential one written out here,
so the reads are the same bytes on every operating system and Python version.

    python cross_os/simulate.py OUTDIR      # writes r_1.fastq, r_2.fastq, ref.fa
"""

from __future__ import annotations

import sys
from pathlib import Path

GENOMES = [("g_high", 250_000, 40), ("g_mid", 180_000, 15), ("g_low", 120_000, 6)]
READ, INSERT_MIN, INSERT_MAX, REPEAT = 150, 320, 480, 3000
# quality character, errors per 10,000 bases at that quality (NovaSeq-style binned qualities)
QUALS = [(ord("F"), 20), (ord(":"), 150), (ord(","), 800), (ord("#"), 3000)]
COMP = bytes.maketrans(b"ACGT", b"TGCA")


class Lcg:
    """64-bit linear congruential generator (Knuth's MMIX constants); top bits returned."""

    def __init__(self, seed: int):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self, n: int) -> int:
        self.s = (self.s * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return (self.s >> 33) % n


def genome(rng: Lcg, n: int) -> bytearray:
    return bytearray(b"ACGT"[rng.next(4)] for _ in range(n))


def main(argv=None) -> int:
    out = Path((argv or sys.argv[1:])[0])
    out.mkdir(parents=True, exist_ok=True)
    rng = Lcg(20261213)
    repeat = genome(rng, REPEAT)
    refs = []
    for name, size, depth in GENOMES:
        g = genome(rng, size)
        at = size // 3
        g[at:at + REPEAT] = repeat
        refs.append((name, bytes(g), depth))
    with open(out / "ref.fa", "wb") as fh:
        for name, g, _ in refs:
            fh.write(b">" + name.encode() + b"\n" + g + b"\n")
    n = 0
    with open(out / "r_1.fastq", "wb") as f1, open(out / "r_2.fastq", "wb") as f2:
        for name, g, depth in refs:
            for _ in range(len(g) * depth // (2 * READ)):
                ins = INSERT_MIN + rng.next(INSERT_MAX - INSERT_MIN)
                start = rng.next(len(g) - ins)
                a = bytearray(g[start:start + READ])
                b = bytearray(g[start + ins - READ:start + ins].translate(COMP)[::-1])
                quals = []
                for read in (a, b):
                    q = bytearray(READ)
                    for i in range(READ):
                        # the chance of a poorer quality rises along the read
                        roll = rng.next(1000)
                        level = 0 if roll >= 60 + i * 2 else (1 if roll >= 20 + i else (2 if roll >= 5 else 3))
                        q[i], per_10k = QUALS[level]
                        if rng.next(10_000) < per_10k:
                            read[i] = b"ACGT"[(b"ACGT".index(read[i]) + 1 + rng.next(3)) % 4]
                    quals.append(bytes(q))
                if rng.next(2):          # either strand of the fragment
                    a, b = b, a
                    quals.reverse()
                n += 1
                head = b"@r%d" % n
                f1.write(head + b"/1\n" + bytes(a) + b"\n+\n" + quals[0] + b"\n")
                f2.write(head + b"/2\n" + bytes(b) + b"\n+\n" + quals[1] + b"\n")
    print(f"{n} read pairs, {sum(len(g) for _, g, _ in refs)} bp in {len(refs)} genomes -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
