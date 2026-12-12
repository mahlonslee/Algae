"""Regenerate the small public test data in tests/data/.

Inputs (both public):
  * PR2 v5.1.0 SSU taxo_long FASTA (github.com/pr2database/pr2database)
  * every RbcL protein in UniProt/Swiss-Prot, e.g. from NCBI's swissprot
    BLAST database: blastdbcmd -db swissprot -target_only -entry <accs>

Outputs:
  * pr2_mini.fasta.gz: PR2 records for Mamiellophyceae and Eustigmatophyceae
    (up to 4 per species, both 18S and plastid 16S) plus one sequence per class
    across all eukaryotes, so trees have a real backbone.
  * query_markers.fasta: the real sequences the synthetic test bins are built
    from: Ostreococcus tauri and Nannochloropsis oceanica 18S and plastid 16S
    (these accessions are left out of pr2_mini, as an unseen genome would be).
  * rbcl_swissprot_lineage.fasta.gz: Swiss-Prot RbcL proteins back-translated to
    DNA with one fixed codon per amino acid, with the genus lineage borrowed
    from PR2. Swiss-Prot has no nucleotide sequences and no Nannochloropsis
    RbcL; the real rbcL reference comes from NCBI (build-rbcl-ncbi). This set
    only exercises the code paths.
  * rbcl_query.faa: the Ostreococcus tauri RbcL protein (Q0P3J3).
"""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from algae_markers.fasta import read_fasta, write_fasta  # noqa: E402
from algae_markers.taxonomy import parse_pr2_header  # noqa: E402

FOCAL_CLASSES = {"Mamiellophyceae", "Eustigmatophyceae"}
QUERIES = {
    # role: (gene, organelle, species, min length)
    "Ostreococcus_tauri_18S": ("18S_rRNA", "nucleus", "Ostreococcus_tauri", 1700),
    "Ostreococcus_tauri_16S_plastid": ("16S_rRNA", "plastid", "Ostreococcus_tauri", 1400),
    "Nannochloropsis_oceanica_18S": ("18S_rRNA", "nucleus", "Nannochloropsis_oceanica", 1700),
    "Nannochloropsis_oceanica_16S_plastid": ("16S_rRNA", "plastid", "Nannochloropsis_oceanica", 1400),
}
# One codon per amino acid (common in plastid genes) for back-translation.
BACK = {
    "A": "GCT", "R": "CGT", "N": "AAT", "D": "GAT", "C": "TGT", "Q": "CAA", "E": "GAA", "G": "GGT",
    "H": "CAT", "I": "ATT", "L": "TTA", "K": "AAA", "M": "ATG", "F": "TTT", "P": "CCT", "S": "TCT",
    "T": "ACT", "W": "TGG", "Y": "TAT", "V": "GTT", "X": "NNN", "*": "TAA",
}


def back_translate(prot: str) -> str:
    return "".join(BACK.get(a, "NNN") for a in prot.upper()) + "TAA"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pr2", type=Path, required=True)
    ap.add_argument("--rbcl", type=Path, required=True, help="Swiss-Prot RbcL proteins FASTA")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)

    records = []
    for header, seq in read_fasta(a.pr2):
        sid, gene, org, lin = parse_pr2_header(header)
        records.append((header, seq.upper().replace("U", "T"), sid, gene, org, lin))

    # Query sequences: the longest clean record of each species and gene.
    queries, query_ids = [], set()
    for role, (gene, org, species, minlen) in QUERIES.items():
        cands = [r for r in records if r[3] == gene and r[4] == org and r[5][-1] == species
                 and len(r[1]) >= minlen and all(c in "ACGT" for c in r[1])]
        best = max(cands, key=lambda r: len(r[1]))
        queries.append((f"{role} {best[2]}", best[1]))
        query_ids.add(best[2])
    write_fasta(a.out / "query_markers.fasta", queries)

    keep, per_species, per_class = [], {}, {}
    for header, seq, sid, gene, org, lin in records:
        if sid in query_ids or (gene, org) not in {("18S_rRNA", "nucleus"), ("16S_rRNA", "plastid")}:
            continue
        if len(seq) < 1200 or sum(c not in "ACGT" for c in seq) > 0.01 * len(seq):
            continue
        if lin[4] in FOCAL_CLASSES:
            k = (gene, lin[-1])
            if per_species.get(k, 0) < 4:
                per_species[k] = per_species.get(k, 0) + 1
                keep.append((header, seq))
        elif lin[0] == "Eukaryota" and not lin[4].endswith("_X"):
            k = (gene, lin[4])
            if k not in per_class or len(seq) > len(per_class[k][1]):
                per_class[k] = (header, seq)
    keep.extend(per_class.values())
    with gzip.open(a.out / "pr2_mini.fasta.gz", "wt", encoding="utf-8", newline="\n") as fh:
        for h, s in keep:
            fh.write(f">{h}\n{s}\n")

    genus_lineage = {}
    for _, _, _, gene, org, lin in records:
        if org in ("nucleus", "") and lin[7] not in genus_lineage:
            genus_lineage[lin[7]] = lin
    rbcl, per_genus, query = [], {}, None
    for header, prot in read_fasta(a.rbcl):
        acc = header.split()[0].split(".")[0]
        organism = header.rsplit("[", 1)[-1].rstrip("]").split()
        genus, species = organism[0], "_".join(organism[:2])
        if acc == "Q0P3J3":
            query = (f"{acc} Ostreococcus_tauri", prot)
            continue  # the query genome's own gene is not a reference
        lin = genus_lineage.get(genus)
        if lin is None or per_genus.get(genus, 0) >= 3:
            continue
        per_genus[genus] = per_genus.get(genus, 0) + 1
        rbcl.append((f"{acc} {';'.join(lin[:8] + (species,))}", back_translate(prot)))
    with gzip.open(a.out / "rbcl_swissprot_lineage.fasta.gz", "wt", encoding="utf-8", newline="\n") as fh:
        for h, s in rbcl:
            fh.write(f">{h}\n{s}\n")
    write_fasta(a.out / "rbcl_query.faa", [query])
    print(f"pr2_mini: {len(keep)}; queries: {len(queries)}; rbcL refs: {len(rbcl)}")


if __name__ == "__main__":
    main()
