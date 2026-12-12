"""Regenerate the search seeds shipped in src/algae_markers/data/.

Seeds are what the extractor searches each bin with. They are a small,
diverse panel, not the reference set used for naming:

* rrna_seeds.fasta: from PR2 (SSU taxo_long FASTA), the longest clean
  sequence per class for nuclear 18S, plastid 16S, mitochondrial 16S and
  bacterial or archaeal 16S. The four kinds compete for every locus, so an
  algal plastid 16S is not mistaken for a bacterium and the other way round.
* rbcl_seeds.faa: RbcL proteins from UniProt/Swiss-Prot, chosen by hand to
  span the green and red plastid forms (IB, ID), cyanobacteria, proteobacteria
  (IA, IC), the dinoflagellate form II and archaeal form III.

Usage:
    python scripts/make_seeds.py --pr2 pr2_version_5.1.0_SSU_taxo_long.fasta.gz \
        --swissprot-rbcl rbcl_swissprot.faa --out src/algae_markers/data

rbcl_swissprot.faa is any FASTA holding the accessions in RBCL_SEEDS, e.g.
`blastdbcmd -db swissprot -entry P00877,Q0P3J3,... > rbcl_swissprot.faa`.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from algae_markers.fasta import read_fasta, write_fasta  # noqa: E402
from algae_markers.taxonomy import parse_pr2_header  # noqa: E402

# (seed class, gene, organelle, domain filter, min len, max len)
RRNA_CLASSES = [
    ("18S_nuclear", "18S_rRNA", "nucleus", "Eukaryota", 1650, 1950),
    ("16S_plastid", "16S_rRNA", "plastid", None, 1300, 1600),
    ("16S_mito", "16S_rRNA", "mitochondrion", None, 900, 2500),
    ("16S_bacteria", "16S_rRNA", "", None, 1350, 1600),
]

# accession -> (seed class, organism)
RBCL_SEEDS = {
    "P00877": ("rbcL_plastid", "Chlamydomonas_reinhardtii"),
    "Q0P3J3": ("rbcL_plastid", "Ostreococcus_tauri"),
    "P12466": ("rbcL_plastid", "Chlorella_vulgaris"),
    "Q9MUT6": ("rbcL_plastid", "Mesostigma_viride"),
    "P06292": ("rbcL_plastid", "Marchantia_polymorpha"),
    "P00876": ("rbcL_plastid", "Nicotiana_tabacum"),
    "P0C510": ("rbcL_plastid", "Oryza_sativa"),
    "P24679": ("rbcL_plastid", "Pinus_radiata"),
    "P00878": ("rbcL_plastid", "Euglena_gracilis"),
    "Q06J26": ("rbcL_plastid", "Bigelowiella_natans"),
    "P24312": ("rbcL_plastid", "Cyanophora_paradoxa"),
    "P51226": ("rbcL_plastid", "Porphyra_purpurea"),
    "Q6B8P0": ("rbcL_plastid", "Gracilaria_tenuistipitata"),
    "P23755": ("rbcL_plastid", "Galdieria_sulphuraria"),
    "Q85G81": ("rbcL_plastid", "Cyanidioschyzon_merolae"),
    "P14957": ("rbcL_plastid", "Guillardia_theta"),
    "Q4G3F4": ("rbcL_plastid", "Emiliania_huxleyi"),
    "A0T0N6": ("rbcL_plastid", "Thalassiosira_pseudonana"),
    "Q9TK52": ("rbcL_plastid", "Phaeodactylum_tricornutum"),
    "P24313": ("rbcL_plastid", "Ectocarpus_siliculosus"),
    "Q5ENN5": ("rbcL_plastid", "Kryptoperidinium_triquetrum_formII"),
    "P00880": ("rbcL_cyanobacteria", "Synechococcus_elongatus"),
    "Q7V2D0": ("rbcL_cyanobacteria", "Prochlorococcus_marinus"),
    "P00879": ("rbcL_cyanobacteria", "Nostoc_sp_PCC7120"),
    "Q7NIM7": ("rbcL_cyanobacteria", "Gloeobacter_violaceus"),
    "Q10WH6": ("rbcL_cyanobacteria", "Trichodesmium_erythraeum"),
    "Q8DIS5": ("rbcL_cyanobacteria", "Thermosynechococcus_vestitus"),
    "P0C2C2": ("rbcL_bacteria", "Cupriavidus_necator"),
    "Q6N9J0": ("rbcL_bacteria", "Rhodopseudomonas_palustris"),
    "P27997": ("rbcL_bacteria", "Cereibacter_sphaeroides"),
    "P22849": ("rbcL_bacteria", "Allochromatium_vinosum"),
    "Q59458": ("rbcL_bacteria", "Hydrogenovibrio_marinus"),
    "Q9ZI34": ("rbcL_bacteria", "Bradyrhizobium_diazoefficiens"),
    "B6YXA9": ("rbcL_archaea", "Thermococcus_onnurineus"),
    "Q8THG2": ("rbcL_archaea", "Methanosarcina_acetivorans"),
}


def make_rrna(pr2: Path) -> list[tuple[str, str]]:
    best: dict[tuple[str, str], tuple[int, str, str]] = {}
    for header, seq in read_fasta(pr2):
        sid, gene, organelle, lineage = parse_pr2_header(header)
        seq = seq.upper().replace("U", "T")
        for cls, g, org, domain, lo, hi in RRNA_CLASSES:
            if gene != g or organelle != org:
                continue
            if domain and lineage[0] != domain:
                continue
            if not lo <= len(seq) <= hi:
                continue
            if sum(c not in "ACGT" for c in seq) > 0.005 * len(seq):
                continue
            klass = lineage[4]
            if klass.endswith("_X"):
                continue
            key = (cls, klass)
            if key not in best or len(seq) > best[key][0]:
                best[key] = (len(seq), sid, seq)
    out = []
    for (cls, klass), (_, sid, seq) in sorted(best.items()):
        out.append((f"{cls}__{sid}__{klass}", seq))
    return out


def make_rbcl(swissprot_faa: Path) -> list[tuple[str, str]]:
    found = {}
    for header, seq in read_fasta(swissprot_faa):
        acc = header.split()[0].split(".")[0]
        if acc in RBCL_SEEDS:
            found[acc] = seq
    missing = sorted(set(RBCL_SEEDS) - set(found))
    if missing:
        raise SystemExit(f"missing RbcL accessions: {missing}")
    return [(f"{RBCL_SEEDS[a][0]}__{a}__{RBCL_SEEDS[a][1]}", found[a]) for a in RBCL_SEEDS]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pr2", type=Path, required=True)
    ap.add_argument("--swissprot-rbcl", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    rrna = make_rrna(a.pr2)
    rbcl = make_rbcl(a.swissprot_rbcl)
    write_fasta(a.out / "rrna_seeds.fasta", rrna)
    write_fasta(a.out / "rbcl_seeds.faa", rbcl)
    counts: dict[str, int] = {}
    for h, _ in rrna:
        counts[h.split("__")[0]] = counts.get(h.split("__")[0], 0) + 1
    print(f"rRNA seeds: {counts}; RbcL seeds: {len(rbcl)}")


if __name__ == "__main__":
    main()
