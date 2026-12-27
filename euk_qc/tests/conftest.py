"""A small builder for synthetic bins with known truth, written to real file
formats (FASTA, Tiara out.txt, DIAMOND outfmt 6, compleasm full_table.tsv)
and checked through the command line, so the parsers are exercised too."""

from __future__ import annotations

import json
import random
from pathlib import Path

import pytest

from euk_qc.cli import main

LINEAGES = {
    "chlamy": "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Chlorophyceae;g__Chlamydomonas",
    "ostreo": "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Mamiellophyceae;g__Ostreococcus",
    "volvox": "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Chlorophyceae;g__Volvox",
    "diatom": "d__Eukaryota;Sar;Stramenopiles;p__Bacillariophyta;c__Bacillariophyceae;g__Phaeodactylum",
    "hapto": "d__Eukaryota;Haptista;p__Haptophyta;c__Prymnesiophyceae;g__Emiliania",
    "euk_only": "d__Eukaryota",
    "thaps": "d__Eukaryota;Sar;Stramenopiles;p__Bacillariophyta;c__Thalassiosirophyceae;g__Thalassiosira",
    "EP00970_Alexandrium_tamarense_P000001": "d__Eukaryota;Sar;Alveolata;c__Dinophyceae;g__Alexandrium",
    "EP00408_Alexandrium_pacificum_P000001": "d__Eukaryota;Sar;Alveolata;c__Dinophyceae;g__Alexandrium",
    "micromonas": "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Mamiellophyceae;g__Micromonas",
    "EP00982_Pelagococcus_subviridis_P000001": "d__Eukaryota;Sar;Stramenopiles;c__Pelagophyceae;g__Pelagococcus",
    "arabidopsis": "d__Eukaryota;k__Viridiplantae;p__Streptophyta;Embryophyta;c__Magnoliopsida;g__Arabidopsis",
    "human": "d__Eukaryota;k__Metazoa;p__Chordata;c__Mammalia;g__Homo",
    "coral": "d__Eukaryota;k__Metazoa;p__Cnidaria;c__Anthozoa;g__Acropora",
    "ecoli": "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;g__Escherichia",
    "synecho": "d__Bacteria;p__Cyanobacteriota;c__Cyanophyceae;g__Synechocystis",
    "rickettsia": "d__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;g__Rickettsia",
    "chlamy_cp": "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Chlorophyceae;g__Chlamydomonas",
}
ORGANELLE_SUBJECTS = {"chlamy_cp": "plastid"}


class Scenario:
    def __init__(self, name="bin1", n_markers=100, seed=1, busco_regions=False):
        self.name = name
        self.busco_regions = busco_regions   # BUSCO 5 MetaEuk style: contig:start-end
        self.n_markers = n_markers
        self.rng = random.Random(seed)
        self.contigs = []          # (id, length, depth, circular)
        self.hits = []             # diamond rows
        self.tiara = {}
        self.marker_rows = []      # (marker, status, contig, start, end)
        self.used_markers = set()
        self.copies = {}           # cid -> (source cid, share of bases changed)

    def contig(self, cid, length, depth=30.0, *, taxon=None, loci=4, pident=60.0, tiara=None,
               markers=0, marker_ids=None, circular=False, extra_taxa=None, contig_hits=True,
               copy_of=None, divergence=0.0):
        """copy_of: start this contig with the sequence of an earlier contig (the
        assembler writing one locus twice), with this share of bases changed."""
        self.contigs.append((cid, length, depth, circular))
        if copy_of:
            self.copies[cid] = (copy_of, divergence)
        if tiara:
            self.tiara[cid] = tiara
        if taxon and contig_hits:
            for i in range(loci):
                start = 1 + i * 1500
                self.hits.append((cid, f"{taxon}", pident, 300, start, start + 899, 1e-30, 200.0))
                for t in extra_taxa or []:      # ties within the top-10% window
                    self.hits.append((cid, f"{t}", pident, 300, start, start + 899, 1e-30, 195.0))
        ids = list(marker_ids or [])
        while len(ids) < markers:
            m = f"m{len(self.used_markers) + len(ids):04d}"
            ids.append(m)
        for j, m in enumerate(ids):
            self.used_markers.add(m)
            self.marker_rows.append((m, cid, 100 + j * 2000, 1900 + j * 2000))
        return self

    def write(self, root: Path) -> dict:
        root.mkdir(parents=True, exist_ok=True)
        bins = root / "bins"
        bins.mkdir(exist_ok=True)
        seqs = {}
        with open(bins / f"{self.name}.fa", "w") as fh:
            for cid, length, depth, circ in self.contigs:
                tag = " circular=true" if circ else ""
                fh.write(f">{cid} depth={depth}{tag}\n")
                seq = "".join(self.rng.choices("ACGT", k=length))
                if cid in self.copies:
                    src, div = self.copies[cid]
                    head = list(seqs[src][:length])
                    for i in self.rng.sample(range(len(head)), int(div * len(head))):
                        head[i] = "ACGT"[("ACGT".index(head[i]) + 1) % 4]
                    seq = "".join(head) + seq[len(head):]
                seqs[cid] = seq
                for i in range(0, length, 80):
                    fh.write(seq[i:i + 80] + "\n")
        with open(root / "tiara.txt", "w") as fh:
            fh.write("sequence_id\tclass_fst_stage\tclass_snd_stage\n")
            for cid, (a, b) in self.tiara.items():
                fh.write(f"{cid}\t{a}\t{b}\n")
        with open(root / "diamond.tsv", "w") as fh:
            for row in self.hits:
                # no staxids column value: subject id is the lineage key
                fh.write("\t".join(str(x) for x in row) + "\t\n")
        with open(root / "lineages.tsv", "w") as fh:
            for k, v in LINEAGES.items():
                fh.write(f"{k}\t{v}\n")
        with open(root / "organelle.tsv", "w") as fh:
            for k, v in ORGANELLE_SUBJECTS.items():
                fh.write(f"{k}\t{v}\n")
        # compleasm full_table.tsv: Single / Duplicated rows, Missing rows for the rest
        counts = {}
        for m, *_ in self.marker_rows:
            counts[m] = counts.get(m, 0) + 1
        with open(root / "full_table.tsv", "w") as fh:
            fh.write("Gene\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tIdentity\t"
                     "Fraction\tFrameshift events\tBest gene\tCodons\n")
            for m, cid, s, e in self.marker_rows:
                status = "Single" if counts[m] == 1 else "Duplicated"
                seq_id = f"{cid}:{s}-{e}" if self.busco_regions else cid
                fh.write(f"{m}\t{status}\t{seq_id}\t{s}\t{e}\t+\t500\t600\t0.8\t1.0\t0\t{m}_x\t0\n")
            for i in range(self.n_markers):
                m = f"m{i:04d}"
                if m not in counts:
                    fh.write(f"{m}\tMissing\n")
        return {"bins": bins, "root": root}

    def run(self, root: Path, *extra) -> dict:
        self.write(root)
        out = root / "out"
        argv = ["run", "--bins", str(root / "bins"), "--out", str(out),
                "--tiara", str(root / "tiara.txt"), "--diamond", str(root / "diamond.tsv"),
                "--lineages", str(root / "lineages.tsv"),
                "--organelle-subjects", str(root / "organelle.tsv"),
                "--markers", str(root / "full_table.tsv"), *extra]
        assert main(argv) == 0
        summary = json.loads((out / f"{self.name}.qc.json").read_text())
        contigs = {}
        for line in (out / f"{self.name}.contigs.tsv").read_text().splitlines()[1:]:
            f = line.split("\t")
            contigs[f[0]] = f[4]
        summary["_contigs"] = contigs
        summary["_out"] = out
        return summary


def clean_alga(name="bin1", completeness=95, rrna=True) -> Scenario:
    """A ~10 Mb green alga in 40 contigs with markers spread across them,
    plus a circular plastid at high depth."""
    s = Scenario(name)
    per = completeness // 40 + 1
    left = completeness
    for i in range(40):
        k = min(per, left)
        left -= k
        s.contig(f"alg_{i}", 250_000, 30.0, taxon="chlamy" if i % 2 == 0 else None,
                 tiara=("eukarya", "n/a"), markers=k, pident=55.0)
    s.contig("cp_1", 150_000, 600.0, taxon="chlamy_cp", tiara=("organelle", "plastid"),
             circular=True, pident=85.0)
    return s


@pytest.fixture
def tmp_root(tmp_path):
    return tmp_path
