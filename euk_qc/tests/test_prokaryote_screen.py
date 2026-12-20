"""Bacterial bins must not pass as algae (peer review 2026-12-14, M2), and lineage labels
must not mix lineages or use NCBI's misplaced red algal class.

Batch 0 and 1: 11 bins that Tiara calls 98-100% bacterial were kept as LQ "algal" bins with
eukaryote labels (c__Chrysophyceae, p__Bacillariophyta;c__Thalassiosirophyceae). Their genes
hit bacteria on some loci and bacterial contaminants of eukaryote reference sets (EukProt's
Dinobryon pediforme) on others, so no domain held a majority and the contigs stayed as
"unknown"."""

from __future__ import annotations

import csv

import pytest

import conftest
from conftest import Scenario, clean_alga

from euk_qc.params import Params
from euk_qc.taxonomy import Taxonomy, apply_rank_overrides, lca, parse_lineage_string
from euk_qc.votes import Locus, consensus

CHRYSO = "d__Eukaryota;Sar;Stramenopiles;c__Chrysophyceae;g__Dinobryon"
EVOSEA = "d__Eukaryota;Amoebozoa;p__Evosea;g__Dictyostelium"


@pytest.fixture(autouse=True)
def _lineages(monkeypatch):
    monkeypatch.setitem(conftest.LINEAGES, "chryso", CHRYSO)
    monkeypatch.setitem(conftest.LINEAGES, "evosea", EVOSEA)


def _locus_hits(s, cid, i, subjects, pident=56.0):
    start = 1 + i * 1500
    for j, taxon in enumerate(subjects):
        s.hits.append((cid, taxon, pident, 300, start, start + 899, 1e-30, 200.0 - j))


def soil_bacterium(tiara=None, contigs=20) -> Scenario:
    """The batch 1 ns1bin0024 shape: per contig, 4 loci hit bacteria only, 3 hit a bacterium
    and a contaminated eukaryote set together (mixed), 3 hit the eukaryote set only."""
    s = Scenario()
    for c in range(contigs):
        cid = f"bac_{c}"
        s.contig(cid, 150_000, 30.0, tiara=tiara, markers=1 if c == 0 else 0)
        for i in range(10):
            subjects = ["ecoli"] if i < 4 else ["ecoli", "chryso"] if i < 7 else ["chryso"]
            _locus_hits(s, cid, i, subjects)
    return s


def _summary_row(out):
    with open(out / "summary.tsv", newline="") as fh:
        return next(csv.DictReader(fh, delimiter="\t"))


def test_soil_bacterium_with_contaminated_eukaryote_hits_is_rejected(tmp_root):
    r = soil_bacterium().run(tmp_root)
    assert r["tier"] == "rejected"
    assert r["alga_call"] == "not_algal"
    assert r["lineage"] == "d__Bacteria"
    assert any("prokaryote bin by DIAMOND votes" in x for x in r["reasons"])
    assert set(r["_contigs"].values()) == {"prokaryote"}
    assert r["eukaryote_locus_share"] == pytest.approx(0.3, abs=0.01)
    row = _summary_row(r["_out"])
    assert row["lineage"] == "d__Bacteria" and row["tier"] == "rejected"
    assert float(row["mixed_locus_share"]) == pytest.approx(0.3, abs=0.01)
    assert row["tiara_prokaryote_fraction"] == ""          # Tiara not given


def test_contig_rule_alone_removes_the_mixed_contigs(tmp_root):
    # with the bin-level screen switched off, the contig rule still removes every contig,
    # so the old "eukaryote share of labelled bp" rule rejects the bin
    cfg = tmp_root / "p.json"
    cfg.write_text('{"min_eukaryote_locus_share": 0.0}')
    r = soil_bacterium().run(tmp_root, "--config", str(cfg))
    assert set(r["_contigs"].values()) == {"prokaryote"}
    assert r["tier"] == "rejected"
    assert r["lineage"] == "d__Bacteria"


def test_tiara_rejects_a_bacterium_whose_genes_all_hit_a_contaminated_set(tmp_root):
    # every locus hits only the contaminated eukaryote set: votes say Eukaryota, so neither
    # vote rule fires; Tiara's bacterial call on 100% of the bp does
    s = Scenario()
    for c in range(12):
        s.contig(f"bac_{c}", 250_000, 30.0, taxon="chryso", loci=6, tiara=("bacteria", "n/a"),
                 markers=1 if c == 0 else 0)
    r = s.run(tmp_root)
    assert r["eukaryote_locus_share"] == 1.0
    assert r["tiara_prokaryote_fraction"] == 1.0
    assert r["tier"] == "rejected"
    assert any("prokaryote bin by Tiara: 100%" in x for x in r["reasons"])
    assert r["lineage"] == "d__Bacteria"


def test_alga_with_some_bacterial_tiara_calls_is_kept(tmp_root):
    # Tiara called 9% of the real Cyanidioschyzon bin bacterial (batch 1); that must not
    # reject an alga
    s = clean_alga(completeness=95)
    for i in range(4):
        s.tiara[f"alg_{i}"] = ("bacteria", "n/a")
    r = s.run(tmp_root)
    assert 0.05 < r["tiara_prokaryote_fraction"] < 0.15
    assert r["tier"] in ("HQ", "MQ")
    assert r["lineage"].startswith("d__Eukaryota;k__Viridiplantae")


def test_novel_alga_with_a_few_mixed_loci_is_kept(tmp_root):
    # low-identity eukaryote hits with one locus in ten tied with a bacterium
    s = Scenario()
    for c in range(30):
        cid = f"alg_{c}"
        s.contig(cid, 300_000, 30.0, markers=3)
        for i in range(10):
            _locus_hits(s, cid, i, ["chlamy", "ecoli"] if i == 0 else ["chlamy"], pident=42.0)
    r = s.run(tmp_root)
    assert r["eukaryote_locus_share"] == pytest.approx(0.9, abs=0.01)
    assert r["tier"] == "MQ"
    assert "prokaryote" not in set(r["_contigs"].values())


# ---- lineage labels


def test_lca_does_not_join_lineages_that_lack_each_others_ranks():
    # NCBI gives Chrysophyceae no phylum and Dictyostelium no class: the batch 1
    # label p__Evosea;c__Chrysophyceae came from joining the two
    got = lca([parse_lineage_string(EVOSEA), parse_lineage_string(CHRYSO)])
    assert got.as_string() == "d__Eukaryota"
    # a member named no deeper than domain is neutral, as before
    got = lca([parse_lineage_string("d__Eukaryota"), parse_lineage_string(CHRYSO)])
    assert got.as_string() == "d__Eukaryota;c__Chrysophyceae;g__Dinobryon"


def test_contig_consensus_does_not_mix_lineages():
    loci = [Locus(parse_lineage_string(EVOSEA), 60.0, 50.0, None),
            Locus(parse_lineage_string(CHRYSO), 40.0, 50.0, None)]
    got = consensus(loci, 0.5).as_string()
    assert "Chrysophyceae" not in got
    assert got == "d__Eukaryota;p__Evosea;g__Dictyostelium"


CYANIDIO = "d__Eukaryota;p__Rhodophyta;c__Bangiophyceae;o__Cyanidiales;g__Cyanidioschyzon"
PORPHYRA = "d__Eukaryota;p__Rhodophyta;c__Bangiophyceae;o__Bangiales;g__Porphyra"


def test_cyanidiales_are_cyanidiophyceae_not_bangiophyceae():
    lin = apply_rank_overrides(parse_lineage_string(CYANIDIO))
    assert lin.at("class") == "Cyanidiophyceae"
    assert "Bangiophyceae" not in lin.clades and "Cyanidiophyceae" in lin.clades
    assert apply_rank_overrides(parse_lineage_string(PORPHYRA)).at("class") == "Bangiophyceae"


def test_cyanidiophyceae_from_ncbi_taxdump(tmp_path):
    # NCBI's own path for Galdieria sulphuraria (checked 2026-12-14)
    nodes = [("1", "1", "no rank"), ("2759", "1", "domain"), ("2763", "2759", "phylum"),
             ("2797", "2763", "class"), ("3039357", "2797", "order"), ("83373", "3039357", "genus"),
             ("130081", "83373", "species"), ("2798", "2797", "order"), ("2799", "2798", "genus")]
    names = {"1": "root", "2759": "Eukaryota", "2763": "Rhodophyta", "2797": "Bangiophyceae",
             "3039357": "Galdieriales", "83373": "Galdieria", "130081": "Galdieria sulphuraria",
             "2798": "Bangiales", "2799": "Porphyra"}
    (tmp_path / "nodes.dmp").write_text("".join(f"{a}\t|\t{b}\t|\t{c}\t|\t\t|\n" for a, b, c in nodes))
    (tmp_path / "names.dmp").write_text(
        "".join(f"{k}\t|\t{v}\t|\t\t|\tscientific name\t|\n" for k, v in names.items()))
    tax = Taxonomy.from_ncbi_taxdump(tmp_path / "nodes.dmp", tmp_path / "names.dmp")
    tax.prepare(["130081", "2799"])
    assert tax.lineage("130081").as_string() == \
        "d__Eukaryota;p__Rhodophyta;c__Cyanidiophyceae;o__Galdieriales;g__Galdieria;s__Galdieria sulphuraria"
    assert tax.lineage("2799").at("class") == "Bangiophyceae"


def test_red_alga_bin_lineage_reads_cyanidiophyceae(tmp_root, monkeypatch):
    monkeypatch.setitem(conftest.LINEAGES, "cyanidio", CYANIDIO)
    s = Scenario()
    for i in range(20):
        s.contig(f"cm_{i}", 500_000, 30.0, taxon="cyanidio", tiara=("eukarya", "n/a"), markers=4, pident=99.0)
    r = s.run(tmp_root)
    assert r["lineage"] == "d__Eukaryota;p__Rhodophyta;c__Cyanidiophyceae"


def test_summary_columns_are_appended_after_marker_set(tmp_root):
    r = clean_alga().run(tmp_root)
    with open(r["_out"] / "summary.tsv", newline="") as fh:
        cols = next(csv.reader(fh, delimiter="\t"))
    assert cols[cols.index("marker_set") + 1:cols.index("marker_set") + 5] == [
        "eukaryote_locus_share", "prokaryote_locus_share", "mixed_locus_share", "tiara_prokaryote_fraction"]


def test_defaults():
    p = Params()
    assert (p.min_eukaryote_locus_share, p.max_tiara_prokaryote_fraction, p.contig_min_eukaryote_share) == \
        (0.75, 0.5, 0.5)
