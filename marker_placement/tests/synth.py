"""Synthetic genome bins built around real public marker sequences.

The marker genes are real (PR2 and Swiss-Prot, see scripts/make_test_data.py);
everything around them is random sequence from a fixed seed, so the tests are
deterministic and the data stays small.
"""

from __future__ import annotations

import random
from pathlib import Path

from algae_markers.fasta import read_fasta, revcomp, write_fasta

DATA = Path(__file__).parent / "data"

# Same codon per amino acid as the rbcL test references (make_test_data.py),
# so nucleotide identity to them tracks protein identity.
BACK = {
    "A": "GCT", "R": "CGT", "N": "AAT", "D": "GAT", "C": "TGT", "Q": "CAA", "E": "GAA", "G": "GGT",
    "H": "CAT", "I": "ATT", "L": "TTA", "K": "AAA", "M": "ATG", "F": "TTT", "P": "CCT", "S": "TCT",
    "T": "ACT", "W": "TGG", "Y": "TAT", "V": "GTT", "X": "NNN", "*": "TAA",
}


def rand_dna(rng: random.Random, n: int, gc: float = 0.5) -> str:
    return "".join(rng.choices("GCAT", weights=[gc / 2, gc / 2, (1 - gc) / 2, (1 - gc) / 2], k=n))


def markers() -> dict[str, str]:
    return {h.split()[0]: s for h, s in read_fasta(DATA / "query_markers.fasta")}


def ostreococcus_rbcl_dna() -> str:
    """O. tauri RbcL protein back-translated (Swiss-Prot has no nucleotides)."""
    prot = next(iter(read_fasta(DATA / "rbcl_query.faa")))[1]
    return "".join(BACK[a] for a in prot) + "TAA"


INTRON_AT = 900
INTRON_LEN = 420


def make_bins(folder: Path, seed: int = 7) -> dict[str, Path]:
    """Write three bins and return their paths.

    ostreococcus.fasta   18S with a 420 bp intron inserted; a plastid contig
                         carrying 16S on the minus strand and rbcL on plus.
    nannochloropsis.fa   18S on the minus strand, plastid 16S at a contig end
                         (truncated by 200 bp, so it must be reported partial).
    empty_bin.fasta      random sequence only.
    """
    rng = random.Random(seed)
    m = markers()
    folder.mkdir(parents=True, exist_ok=True)

    o18 = m["Ostreococcus_tauri_18S"]
    o18_intron = o18[:INTRON_AT] + rand_dna(rng, INTRON_LEN, 0.35) + o18[INTRON_AT:]
    ostreo = [
        ("nuc_contig_1 len=?", rand_dna(rng, 3000, 0.58) + o18_intron + rand_dna(rng, 2500, 0.58)),
        ("nuc_contig_2", rand_dna(rng, 20000, 0.58)),
        ("plastid_contig",
         rand_dna(rng, 1500, 0.4) + revcomp(m["Ostreococcus_tauri_16S_plastid"]) + rand_dna(rng, 2000, 0.4)
         + ostreococcus_rbcl_dna() + rand_dna(rng, 1200, 0.4)),
    ]
    nanno16 = m["Nannochloropsis_oceanica_16S_plastid"]
    nanno = [
        ("NODE_1_length_9000", rand_dna(rng, 4000, 0.54) + revcomp(m["Nannochloropsis_oceanica_18S"])
         + rand_dna(rng, 3000, 0.54)),
        ("NODE_2_plastid", rand_dna(rng, 2500, 0.35) + nanno16[:-200]),
    ]
    empty = [("random_1", rand_dna(rng, 50000)), ("random_2", rand_dna(rng, 30000, 0.65))]

    paths = {
        "ostreococcus": folder / "ostreococcus.fasta",
        "nannochloropsis": folder / "nannochloropsis.fa",
        "empty_bin": folder / "empty_bin.fasta",
    }
    write_fasta(paths["ostreococcus"], ostreo)
    write_fasta(paths["nannochloropsis"], nanno)
    write_fasta(paths["empty_bin"], empty)
    return paths
