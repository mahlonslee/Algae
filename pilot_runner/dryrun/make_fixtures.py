"""Build the small stand-in references and genomes for the pilot runner dry run.

Writes into OUT (a folder that may contain spaces):

  taxdump/nodes.dmp, names.dmp     a 20-node NCBI-format taxonomy
  prot.faa, prot.accession2taxid   synthetic proteins for an alga, a bacterium and a human
  algae_ref.dmnd                   real DIAMOND database with that taxonomy (if diamond is given)
  genomes/                         the bins the stand-in solver hands out:
      alga.fa      ~200 kb "Ostreococcus" bin: genes for the proteins above plus real 18S
      bacterium.fa ~120 kb "Escherichia" bin
      tiny.fa      a 3 kb fragment (below the eukaryote-check size)
      plastid.fa   a circle carrying real Ostreococcus plastid 16S
  marker_refs/                     real algae_markers references, built from the PR2 test subset

Usage: python make_fixtures.py OUT [--diamond PATH] [--tool-dir DIR] [--python PATH]
"""

from __future__ import annotations

import argparse
import os
import random
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MARKER_DATA = REPO / "marker_placement" / "tests" / "data"
MARKERS_SRC = REPO / "marker_placement" / "src"

NODES = [  # taxid, parent, rank, name
    (1, 1, "no rank", "root"),
    (131567, 1, "no rank", "cellular organisms"),
    (2759, 131567, "superkingdom", "Eukaryota"),
    (33090, 2759, "kingdom", "Viridiplantae"),
    (3041, 33090, "phylum", "Chlorophyta"),
    (2201463, 3041, "class", "Mamiellophyceae"),
    (2201464, 2201463, "order", "Mamiellales"),
    (2201465, 2201464, "family", "Bathycoccaceae"),
    (70447, 2201465, "genus", "Ostreococcus"),
    (70448, 70447, "species", "Ostreococcus tauri"),
    (2, 131567, "superkingdom", "Bacteria"),
    (1224, 2, "phylum", "Pseudomonadota"),
    (1236, 1224, "class", "Gammaproteobacteria"),
    (91347, 1236, "order", "Enterobacterales"),
    (543, 91347, "family", "Enterobacteriaceae"),
    (561, 543, "genus", "Escherichia"),
    (562, 561, "species", "Escherichia coli"),
    (33208, 2759, "kingdom", "Metazoa"),
    (7711, 33208, "phylum", "Chordata"),
    (40674, 7711, "class", "Mammalia"),
    (9605, 40674, "genus", "Homo"),
    (9606, 9605, "species", "Homo sapiens"),
]

AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = {"A": "GCT", "C": "TGC", "D": "GAC", "E": "GAA", "F": "TTC", "G": "GGT", "H": "CAC",
         "I": "ATC", "K": "AAA", "L": "CTG", "M": "ATG", "N": "AAC", "P": "CCG", "Q": "CAG",
         "R": "CGT", "S": "TCT", "T": "ACC", "V": "GTT", "W": "TGG", "Y": "TAC"}


def read_fasta(path: Path) -> dict[str, str]:
    out, name = {}, None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = ""
        elif name:
            out[name] += line.strip()
    return out


def wrap(seq: str, n: int = 80) -> str:
    return "\n".join(seq[i:i + n] for i in range(0, len(seq), n))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--diamond", default="")
    ap.add_argument("--tool-dir", default="")
    ap.add_argument("--python", default=sys.executable)
    a = ap.parse_args()
    out: Path = a.out
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(7)

    tax = out / "taxdump"
    tax.mkdir(exist_ok=True)
    with open(tax / "nodes.dmp", "w", newline="\n") as fh:
        for tid, parent, rank, _ in NODES:
            fh.write(f"{tid}\t|\t{parent}\t|\t{rank}\t|\t\t|\n")
    with open(tax / "names.dmp", "w", newline="\n") as fh:
        for tid, _, _, name in NODES:
            fh.write(f"{tid}\t|\t{name}\t|\t\t|\tscientific name\t|\n")

    # proteins: 60 algal, 40 bacterial, 5 human
    prots: list[tuple[str, int, str]] = []
    for prefix, taxid, n in (("ALG", 70448, 60), ("BAC", 562, 40), ("HUM", 9606, 5)):
        for i in range(n):
            seq = "M" + "".join(rng.choice(AA) for _ in range(249))
            prots.append((f"{prefix}{i:05d}.1", taxid, seq))
    with open(out / "prot.faa", "w", newline="\n") as fh:
        for acc, _, seq in prots:
            fh.write(f">{acc}\n{wrap(seq)}\n")
    with open(out / "prot.accession2taxid", "w", newline="\n") as fh:
        fh.write("accession\taccession.version\ttaxid\tgi\n")
        for acc, taxid, _ in prots:
            fh.write(f"{acc.split('.')[0]}\t{acc}\t{taxid}\t0\n")

    def spacer(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    def gene_contigs(prefix, prot_prefix, per_contig, depth, length):
        contigs = []
        genes = [p for p in prots if p[0].startswith(prot_prefix)]
        for i in range(0, len(genes), per_contig):
            body = ""
            for _, _, s in genes[i:i + per_contig]:
                body += spacer(400) + "".join(CODON[c] for c in s) + "TAA"
            body += spacer(max(0, length - len(body)))
            contigs.append((f"{prefix}_{i // per_contig + 1:03d} depth={depth}", body))
        return contigs

    genomes = out / "genomes"
    genomes.mkdir(exist_ok=True)
    markers = read_fasta(MARKER_DATA / "query_markers.fasta")
    alga = gene_contigs("alg", "ALG", 2, 38.5, 6000)
    alga.append(("alg_rrna depth=41.0", spacer(800) + markers["Ostreococcus_tauri_18S"] + spacer(800)))
    alga += [(f"alg_nc_{i:03d} depth=37.0", spacer(5000)) for i in range(5)]
    bact = gene_contigs("bac", "BAC", 2, 12.0, 5000)
    files = {
        "alga.fa": alga,
        "bacterium.fa": bact,
        "tiny.fa": [("frag_001", spacer(3000))],
        "plastid.fa": [("circ_001 circular=true depth=210.0",
                        spacer(1500) + markers["Ostreococcus_tauri_16S_plastid"] + spacer(1500))],
    }
    for name, contigs in files.items():
        with open(genomes / name, "w", newline="\n") as fh:
            for head, seq in contigs:
                fh.write(f">{head}\n{wrap(seq)}\n")

    if a.diamond:
        subprocess.run([a.diamond, "makedb", "--in", str(out / "prot.faa"), "-d", str(out / "algae_ref"),
                        "--taxonmap", str(out / "prot.accession2taxid"),
                        "--taxonnodes", str(tax / "nodes.dmp"), "--taxonnames", str(tax / "names.dmp")],
                       check=True, capture_output=True)

    refs = out / "marker_refs"
    if not (refs / "18S").is_dir():
        env = dict(os.environ, PYTHONPATH=str(MARKERS_SRC))
        cmd = [a.python, "-m", "algae_markers"]
        if a.tool_dir:
            cmd += ["--tool-dir", a.tool_dir]
        cmd += ["build-ref", "--pr2", str(MARKER_DATA / "pr2_mini.fasta.gz"), "--out", str(refs),
                "--min-length", "800", "--threads", "2"]
        subprocess.run(cmd, check=True, env=env)
    print(f"fixtures in {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
