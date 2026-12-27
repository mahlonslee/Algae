"""Build the rRNA seed panel shipped as euk_qc/data/rrna_seeds.fasta.gz.

The panel is what `euk_qc scan-rrna` searches each contig set with (blastn).
Every locus is given to the class whose seed scores best, so the nuclear
classes compete with the prokaryote, plastid and mitochondrial ones:

  nuclear  18S_nuclear  PR2 18S, longest clean sequence per class (the same
                        222 seeds algae_markers ships)
           5.8S_nuclear Rfam RF00002, leader-clustered for diversity
           28S_nuclear  Rfam RF02543 (LSU_rRNA_eukarya), leader-clustered
  decoys   16S_plastid, 16S_mito, 16S_bacteria  PR2, as in algae_markers
           23S_bacteria Rfam RF02541 (holds plastid 23S too)
           23S_archaea  Rfam RF02540

PR2's 16S_bacteria class holds the archaea too. Seeds are then cleaned with an
all-against-all blastn: a seed whose best hit of another class outscores its
best hit of its own class is dropped (Rfam "full" regions and PR2 hold a few
mislabelled or chimeric sequences), repeated until no such seed is left.

Rfam is CC0; files from https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/fasta_files/
(each downloaded once). Usage:

  python make_rrna_seeds.py --rfam-dir rfam/ --pr2-seeds algae_markers/data/rrna_seeds.fasta \
      --blastn blastn --makeblastdb makeblastdb --out rrna_seeds.fasta.gz
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import random
import re
import subprocess
import tempfile
from pathlib import Path

# class -> (Rfam family, min len, max len, max seeds, leader-cluster Jaccard cut)
RFAM = {
    "5.8S_nuclear": ("RF00002", 140, 175, 60, 0.35),
    "28S_nuclear": ("RF02543", 3000, 5600, 90, 0.20),
    "23S_bacteria": ("RF02541", 2700, 3100, 70, 0.20),
    "23S_archaea": ("RF02540", 2700, 3200, 20, 0.20),
}
# Rfam "full" regions that hold something other than rRNA. QGOO02012141.1: bases 1780 to 2752 are the
# reverse strand of an ADP/ATP carrier protein gene (324 codons without a stop), with rRNA only around
# it. The same gene, 67% identical, was reported as an 857 bp piece of 28S in all seven Cyanidioschyzon
# pilot bins, at 24.3% of the seed against the 25% that counts.
EXCLUDE = ("QGOO02012141.1_1-3546",)
PR2_CLASSES = ("18S_nuclear", "16S_plastid", "16S_mito", "16S_bacteria")
K = 12
SKETCH = 300


def read_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    name, seq = None, []
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line)
    if name:
        yield name, "".join(seq)


def sketch(seq):
    hs = set()
    for i in range(len(seq) - K + 1):
        hs.add(int.from_bytes(hashlib.blake2b(seq[i:i + K].encode(), digest_size=8).digest(), "little"))
    return set(sorted(hs)[:SKETCH])


def jaccard(a, b):
    return len(a & b) / max(1, len(a | b))


def pick(path, lo, hi, n_max, cut, rng):
    cands = []
    for name, s in read_fasta(path):
        if name.replace("/", "_") in EXCLUDE:
            continue
        s = s.upper().replace("U", "T")
        if not lo <= len(s) <= hi or re.search(r"[^ACGT]", s) and len(re.findall(r"[^ACGT]", s)) > 0.002 * len(s):
            continue
        cands.append((name, s))
    rng.shuffle(cands)
    cands = cands[:4000]
    chosen = []
    for name, s in cands:
        sk = sketch(s)
        if all(jaccard(sk, c[2]) < cut for c in chosen):
            chosen.append((name, s, sk))
            if len(chosen) >= n_max:
                break
    return [(n, s) for n, s, _ in chosen], len(cands)


def conflicts(seqs, blastn, makeblastdb, threads):
    """Seeds whose best other-class hit outscores their best same-class hit."""
    with tempfile.TemporaryDirectory() as td:
        fa = Path(td) / "s.fa"
        fa.write_text("".join(f">{n}\n{s}\n" for n, s in seqs))
        subprocess.run([makeblastdb, "-in", str(fa), "-dbtype", "nucl", "-out", str(Path(td) / "db")],
                       check=True, capture_output=True)
        out = subprocess.run([blastn, "-task", "blastn", "-query", str(fa), "-db", str(Path(td) / "db"),
                              "-outfmt", "6 qseqid sseqid bitscore", "-evalue", "1e-10",
                              "-max_target_seqs", str(len(seqs) + 10), "-num_threads", str(threads)],
                             check=True, capture_output=True, text=True).stdout
    best = {}
    for line in out.splitlines():
        q, s, b = line.split("\t")
        if q == s:
            continue
        key = (q, q.split("__")[0] == s.split("__")[0])
        best[key] = max(best.get(key, 0.0), float(b))
    return {q for (q, same), b in best.items() if not same and b > best.get((q, True), 0.0)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rfam-dir", required=True)
    ap.add_argument("--pr2-seeds", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--blastn", default="blastn")
    ap.add_argument("--makeblastdb", default="makeblastdb")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    rng = random.Random(20261214)
    out = []
    for name, s in read_fasta(a.pr2_seeds):
        cls = name.split("__")[0]
        if cls in PR2_CLASSES:
            out.append((f"{cls}__{name.split('__', 1)[1]}", s.upper().replace("U", "T")))
    for cls, (fam, lo, hi, n_max, cut) in RFAM.items():
        picked, n = pick(Path(a.rfam_dir) / f"{fam}.fa.gz", lo, hi, n_max, cut, rng)
        print(f"{cls}: {len(picked)} seeds from {n} clean {fam} sequences")
        out += [(f"{cls}__{fam}_{nm.replace('/', '_')}", s) for nm, s in picked]
    while True:
        bad = conflicts(out, a.blastn, a.makeblastdb, a.threads)
        if not bad:
            break
        print(f"dropping {len(bad)} seeds that score higher against another class: " + ", ".join(sorted(bad)))
        out = [(n, s) for n, s in out if n not in bad]
    counts = {}
    for n, _ in out:
        counts[n.split("__")[0]] = counts.get(n.split("__")[0], 0) + 1
    print(counts)
    with gzip.open(a.out, "wt", newline="\n") as fh:
        for n, s in out:
            fh.write(f">{n}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")
    print(f"{len(out)} seeds -> {a.out}")


if __name__ == "__main__":
    main()
