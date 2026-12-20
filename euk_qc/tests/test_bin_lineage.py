"""The bin lineage in summary.tsv, for algae outside Viridiplantae.

NCBI gives a kingdom rank only to Viridiplantae, Metazoa and Fungi, so a
diatom or Nannochloropsis lineage goes straight from domain to phylum. The bin
lineage used to stop at d__Eukaryota for those, and a handful of green
contigs in a diatom bin could hang k__Viridiplantae on it."""

from __future__ import annotations

import csv
import json
from types import SimpleNamespace

from conftest import Scenario
from fake_ncbi import NODES
from test_organelles import Sample

from euk_qc.cli import main
from euk_qc.core import ContigCall, bin_lineage
from euk_qc.params import Params
from euk_qc.taxonomy import parse_lineage_string
from euk_qc.votes import ContigVote

DIATOM = "d__Eukaryota;p__Bacillariophyta;c__Bacillariophyceae"
CHLAMY = "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Chlorophyceae"


def diatom_bin(green_contig_bp: int = 0) -> Scenario:
    s = Scenario()
    for i in range(15):
        s.contig(f"pt_{i}", 300_000, 40.0, taxon="diatom" if i % 2 == 0 else None,
                 tiara=("eukarya", "n/a"), markers=4, pident=55.0)
    if green_contig_bp:
        s.contig("green_1", green_contig_bp, 40.0, taxon="chlamy", tiara=("eukarya", "n/a"), pident=60.0)
    return s


def _summary(out):
    with open(out / "summary.tsv", newline="") as fh:
        return {r["bin"]: r for r in csv.DictReader(fh, delimiter="\t")}


def test_diatom_bin_lineage_reaches_class(tmp_path):
    r = diatom_bin().run(tmp_path)
    assert r["lineage"] == DIATOM
    assert _summary(r["_out"])["bin1"]["lineage"] == DIATOM


def test_a_few_green_contigs_do_not_make_a_diatom_viridiplantae(tmp_path):
    # the batch 0 Phaeodactylum symptom: 'd__Eukaryota;k__Viridiplantae;p__Bacillariophyta;...'
    r = diatom_bin(green_contig_bp=30_000).run(tmp_path)
    assert r["lineage"] == DIATOM
    assert "Viridiplantae" not in r["lineage"]
    assert r["chimera"]["status"] == "pass"       # 30 kb is under min_foreign_bp, as before


def test_diatom_bin_lineage_from_ncbi_taxdump(tmp_path):
    # the PC path: DIAMOND hits carry staxids, lineages come from nodes.dmp/names.dmp
    td = tmp_path / "taxdump"
    td.mkdir()
    (td / "nodes.dmp").write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\t\t|\n" for t, p, r, _ in NODES))
    (td / "names.dmp").write_text("".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, _, _, n in NODES))
    s = diatom_bin(green_contig_bp=30_000)
    root = tmp_path / "w"
    s.write(root)
    taxids = {"diatom": "2850", "chlamy": "3055"}
    rows = []
    for line in (root / "diamond.tsv").read_text().splitlines():
        f = line.split("\t")
        f[8] = taxids[f[1]]
        rows.append("\t".join(f) + "\n")
    (root / "diamond.tsv").write_text("".join(rows))
    out = root / "out"
    assert main(["run", "--bins", str(root / "bins"), "--out", str(out), "--tiara", str(root / "tiara.txt"),
                 "--diamond", str(root / "diamond.tsv"), "--taxdump", str(td),
                 "--markers", str(root / "full_table.tsv")]) == 0
    lineage = json.loads((out / "bin1.qc.json").read_text())["lineage"]
    # the fake taxdump has no class node for Phaeodactylum, so the walk ends at phylum
    assert lineage == "d__Eukaryota;p__Bacillariophyta"


def test_run_summary_lets_the_diatom_plastid_pair(tmp_path):
    r = diatom_bin().run(tmp_path / "run")
    row = _summary(r["_out"])["bin1"]
    s = (Sample().nuclear("bin1", row["lineage"], 40.0).nuclear("bin2", CHLAMY, 30.0)
         .seq("ns1circ0001", "cp1", 117_000, 800.0, taxa=["diatom_cp"], circular=True))
    f = s.run(tmp_path / "org", "--circular-glob", "ns1circ*")["files"]["ns1circ0001"]
    assert f["category"] == "plastid"
    assert f["paired_bin"] == "bin1"
    assert f["pair_basis"] == "lineage agrees to class"


def test_green_alga_lineage_unchanged(tmp_path):
    s = Scenario()
    for i in range(20):
        s.contig(f"g_{i}", 300_000, 30.0, taxon="chlamy" if i % 3 else None, tiara=("eukarya", "n/a"), markers=3)
    assert s.run(tmp_path)["lineage"] == CHLAMY


# ---- the walk itself, on hand-made calls


def _call(cid, length, lineage, n_loci=4):
    vote = ContigVote(cid)
    vote.lineage = parse_lineage_string(lineage)
    vote.loci = [None] * n_loci
    return ContigCall(SimpleNamespace(id=cid, length=length), "eukaryote", "", vote=vote)


def _lin(*calls):
    return bin_lineage(list(calls), Params())


def test_domain_only_contigs_are_neutral():
    # a novel diatom: most contigs only reach domain, a few reach class
    assert _lin(_call("a", 5_000_000, "d__Eukaryota"),
                _call("b", 400_000, DIATOM)) == DIATOM


def test_no_majority_ends_the_walk_without_mixing_lineages():
    assert _lin(_call("a", 1_000_000, DIATOM),
                _call("b", 1_000_000, CHLAMY)) == "d__Eukaryota"


def test_majority_green_bin_keeps_kingdom_and_drops_the_minority():
    assert _lin(_call("a", 3_000_000, CHLAMY),
                _call("b", 1_000_000, DIATOM)) == CHLAMY


def test_a_rank_winner_drops_the_contigs_that_lack_the_rank():
    # green contigs named only to kingdom hold the majority; the diatom minority has no
    # kingdom and must not go on to supply the phylum and class of a "green" bin
    assert _lin(_call("a", 5_100_000, "d__Eukaryota;k__Viridiplantae"),
                _call("b", 4_900_000, DIATOM)) == "d__Eukaryota;k__Viridiplantae"
    # contigs named no deeper than the winner stay neutral and do not block it
    assert _lin(_call("a", 3_000_000, CHLAMY), _call("b", 1_000_000, DIATOM),
                _call("c", 9_000_000, "d__Eukaryota")) == CHLAMY


def test_contigs_with_too_few_loci_do_not_vote():
    assert _lin(_call("a", 1_000_000, DIATOM),
                _call("b", 9_000_000, CHLAMY, n_loci=1)) == DIATOM


def test_no_assigned_contigs_gives_empty_lineage():
    assert _lin(_call("a", 1_000_000, "", n_loci=0)) == ""
