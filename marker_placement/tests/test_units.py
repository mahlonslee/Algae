"""Unit tests that need no external programs."""

from __future__ import annotations

import json
import random
from pathlib import Path

import pytest

from algae_markers.extract import ExtractParams, Hsp, Locus, best_chain, build_locus, cluster_hsps, suppress_overlaps
from algae_markers.fasta import read_fasta, revcomp, translate, write_fasta
from algae_markers.ncbi import NcbiClient, fetch_rbcl, is_rbcl, parse_cds_fasta_header, parse_taxonomy_xml
from algae_markers.newick import parse_newick
from algae_markers.pipeline import summarise_bin
from algae_markers.place import Placement
from algae_markers.taxonomy import (
    DEFAULT_THRESHOLDS,
    consistent,
    host_category,
    lca,
    lineage_from_str,
    normalise_lineage,
    parse_pr2_header,
)
from algae_markers.tools import Toolbox, blast_db_args

PR2_HEADER = (
    "AB052273.1.1752_U|18S_rRNA|nucleus|strain_MBIC10090|Eukaryota|TSAR|Stramenopiles|Gyrista|"
    "Eustigmatophyceae|Eustigmatophyceae_X|Eustigmatophyceae_XX|Nannochloropsis|Nannochloropsis_oceanica"
)


# ---------------------------------------------------------------- fasta

def test_fasta_roundtrip_gz(tmp_path: Path):
    import gzip

    recs = [("a desc", "ACGT" * 50), ("b", "TTTT")]
    write_fasta(tmp_path / "x.fa", recs)
    assert list(read_fasta(tmp_path / "x.fa")) == recs
    with gzip.open(tmp_path / "x.fa.gz", "wt") as fh:
        fh.write(">a desc\r\nACGT\r\nAC\r\n>b\nTT\n")
    assert list(read_fasta(tmp_path / "x.fa.gz")) == [("a desc", "ACGTAC"), ("b", "TT")]


def test_revcomp_translate():
    assert revcomp("AACGTN") == "NACGTT"
    assert translate("ATGTTTTAA") == "MF*"
    assert translate("ATGNNN") == "MX"


# ---------------------------------------------------------------- taxonomy

def test_parse_pr2_header():
    sid, gene, org, lin = parse_pr2_header(PR2_HEADER)
    assert (sid, gene, org) == ("AB052273.1.1752_U", "18S_rRNA", "nucleus")
    assert lin[4] == "Eustigmatophyceae" and lin[-1] == "Nannochloropsis_oceanica"
    plas = PR2_HEADER.replace("nucleus", "plastid").replace("|Nannochloropsis|", "|Nannochloropsis:plas|")
    assert parse_pr2_header(plas)[3][7] == "Nannochloropsis"


def test_normalise_fills_missing_ranks():
    lin = normalise_lineage(["Eukaryota", "TSAR", "", "", "Bacillariophyceae"])
    assert lin[2] == "TSAR_X" and lin[3] == "TSAR_X" and lin[5] == "Bacillariophyceae_X"
    assert len(lin) == 9


def test_lca_and_consistency():
    a = lineage_from_str("Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Bathycoccaceae;Ostreococcus;Ostreococcus_tauri")
    b = a[:-1] + ("Ostreococcus_lucimarinus",)
    c = a[:6] + ("Mamiellaceae", "Micromonas", "Micromonas_pusilla")
    assert lca([a, b]) == a[:8]
    assert lca([a, b, c]) == a[:6]
    assert consistent(a[:6], a) and not consistent(a, c)


def test_thresholds_and_novelty():
    t = DEFAULT_THRESHOLDS["18S"]
    assert t.novelty(99.5) == "known_species"
    assert t.novelty(98.0) == "new_species_candidate"
    assert t.novelty(94.0) == "new_genus_candidate"
    assert t.novelty(70.0) == "new_class_or_deeper"
    assert DEFAULT_THRESHOLDS["rbcL"].novelty(96.0) == "new_species_candidate"


def test_host_category():
    assert host_category(("Eukaryota", "Obazoa", "Opisthokonta", "Metazoa")) == "animal"
    assert host_category(("Eukaryota", "Archaeplastida", "Chlorophyta")) is None


# ---------------------------------------------------------------- extraction

def _hsp(qs, qe, lo, hi, strand=1, bits=500.0, seed="18S_nuclear__S1__X", unit=1, qlen=1800):
    return Hsp(seed=seed, contig="c1", pident=99.0, length=qe - qs + 1, qs=qs, qe=qe, lo=lo, hi=hi,
               strand=strand, bits=bits, qlen=qlen, slen=10000, unit=unit)


def _contig_with_gene(rng, gene, intron_at=None, intron_len=0, minus=False):
    left = "".join(rng.choices("ACGT", k=1000))
    right = "".join(rng.choices("ACGT", k=1000))
    body = gene
    if intron_at:
        body = gene[:intron_at] + "".join(rng.choices("AT", k=intron_len)) + gene[intron_at:]
    if minus:
        body = revcomp(body)
    return left + body + right


@pytest.mark.parametrize("minus", [False, True])
def test_build_locus_excises_intron_and_extends(minus):
    rng = random.Random(1)
    gene = "".join(rng.choices("ACGT", k=1800))
    contig = _contig_with_gene(rng, gene, intron_at=900, intron_len=400, minus=minus)
    # Seed aligned to gene positions 21..900 and 901..1780 (ends unaligned).
    if not minus:
        h1 = _hsp(21, 900, 1021, 1900)
        h2 = _hsp(901, 1780, 2301, 3180)
    else:
        L = len(contig)
        # gene position g (1-based) sits at contig position L-1000-(g + intron)+1 on the minus strand
        h1 = _hsp(21, 900, 1000 + 400 + 900 + 1, 1000 + 400 + 1800 - 20, strand=-1)
        h2 = _hsp(901, 1780, 1000 + 20 + 1, 1000 + 900, strand=-1)
        assert L == 1000 + 2200 + 1000
    bits, chain = best_chain([h2, h1], max_gap=2500, overlap_tol=20)
    assert [h.qs for h in chain] == [21, 901]
    loc = build_locus("b", "contig1", contig, chain, bits, (None, 0.0), ExtractParams())
    assert loc.introns == [400]
    assert loc.sequence == gene  # intron removed, 20 nt extended at each end
    assert loc.strand == ("-" if minus else "+")
    assert not loc.partial


@pytest.mark.parametrize("minus", [False, True])
@pytest.mark.parametrize("gap", [40, -30])
def test_build_locus_keeps_unaligned_exon_beside_intron(minus, gap):
    """Hits that stop short of the intron (gap > 0) must not lose exon bases;
    hits that overlap on the seed (gap < 0) must not write bases twice."""
    rng = random.Random(3)
    gene = "".join(rng.choices("ACGT", k=1800))
    contig = _contig_with_gene(rng, gene, intron_at=900, intron_len=400, minus=minus)
    # gene position g -> contig position (plus strand); hits that overlap on
    # the seed run |gap|/2 bases into the intron on each side
    pos = lambda g: 1000 + g + (400 if g > 900 else 0)
    if gap > 0:
        a_end, b_start = 900 - gap // 2, 901 + gap - gap // 2
        a_hi, b_lo = pos(a_end), pos(b_start)
    else:
        a_end, b_start = 900 - gap // 2, 901 + gap // 2
        a_hi, b_lo = pos(900) - gap // 2, pos(901) + gap // 2
    if not minus:
        h1 = _hsp(21, a_end, pos(21), a_hi)
        h2 = _hsp(b_start, 1780, b_lo, pos(1780))
    else:
        L = len(contig)
        mpos = lambda g: L - pos(g) + 1
        h1 = _hsp(21, a_end, L - a_hi + 1, mpos(21), strand=-1)
        h2 = _hsp(b_start, 1780, mpos(1780), L - b_lo + 1, strand=-1)
    bits, chain = best_chain([h1, h2], max_gap=2500, overlap_tol=40)
    loc = build_locus("b", "contig1", contig, chain, bits, (None, 0.0), ExtractParams())
    assert abs(loc.introns[0] - 400) <= abs(gap) and len(loc.introns) == 1
    assert loc.sequence == gene


def test_build_locus_protein_extension_keeps_frame():
    rng = random.Random(2)
    prot_len = 470
    gene = "ATG" + "".join(rng.choice(["GCT", "AAA", "CTG", "GGT"]) for _ in range(prot_len - 2)) + "TAA"
    contig = "C" * 500 + gene + "C" * 500
    # Protein seed aligned at aa 11..460 -> nt 531..1880 of the contig.
    h = _hsp(11, 460, 500 + 30 + 1, 500 + 1380, unit=3, qlen=470, seed="rbcL_plastid__X__Y")
    loc = build_locus("b", "c", contig, [h], h.bits, (None, 0.0), ExtractParams())
    assert len(loc.sequence) % 3 == 0
    assert loc.sequence.startswith("ATG")
    assert loc.internal_stops == 0


def test_cluster_and_overlap_suppression():
    hs = [_hsp(1, 500, 100, 600), _hsp(501, 1000, 900, 1400), _hsp(1, 500, 9000, 9500)]
    assert [len(c) for c in cluster_hsps(hs, 2500)] == [2, 1]

    def locus(start, end, bits, cls):
        return Locus(bin="b", contig="c", start=start, end=end, strand="+", seed_class=cls, marker=None,
                     seed="s", seed_coverage=1.0, chain_bits=bits, runner_up_class=None, runner_up_bits=0)

    kept = suppress_overlaps([locus(100, 1700, 2800, "16S_plastid"), locus(60, 700, 377, "16S_mito"),
                              locus(5000, 6400, 900, "rbcL_plastid")])
    assert sorted(l.seed_class for l in kept) == ["16S_plastid", "rbcL_plastid"]


# ---------------------------------------------------------------- newick

def test_newick_distances_and_sister():
    t = parse_newick("((A:0.1,QUERY:0.2)0.95:0.05,(B:0.3,C:0.3)0.80:0.1,D:0.9);")
    d = t.distances_from("QUERY")
    assert d["A"] == pytest.approx(0.3)
    assert d["D"] == pytest.approx(1.15)
    sister, support = t.sister("QUERY", outgroup="D")
    assert sister == ["A"] and support == pytest.approx(0.95)
    sister, _ = t.sister("QUERY", outgroup="A")
    assert sorted(sister) == ["B", "C", "D"]


# ---------------------------------------------------------------- NCBI builder (offline)

TAXON_XML = b"""<?xml version="1.0"?>
<TaxaSet><Taxon><TaxId>70448</TaxId><ScientificName>Ostreococcus tauri</ScientificName><Rank>species</Rank>
<LineageEx>
<Taxon><TaxId>2759</TaxId><ScientificName>Eukaryota</ScientificName><Rank>superkingdom</Rank></Taxon>
<Taxon><TaxId>33090</TaxId><ScientificName>Viridiplantae</ScientificName><Rank>kingdom</Rank></Taxon>
<Taxon><TaxId>3041</TaxId><ScientificName>Chlorophyta</ScientificName><Rank>phylum</Rank></Taxon>
<Taxon><TaxId>2</TaxId><ScientificName>Mamiellophyceae</ScientificName><Rank>class</Rank></Taxon>
<Taxon><TaxId>3</TaxId><ScientificName>Mamiellales</ScientificName><Rank>order</Rank></Taxon>
<Taxon><TaxId>4</TaxId><ScientificName>Bathycoccaceae</ScientificName><Rank>family</Rank></Taxon>
<Taxon><TaxId>5</TaxId><ScientificName>Ostreococcus</ScientificName><Rank>genus</Rank></Taxon>
</LineageEx></Taxon></TaxaSet>"""


def test_ncbi_parsers():
    acc, tags = parse_cds_fasta_header(
        "lcl|CR954199.1_cds_CAL36395.1_42 [gene=rbcL] [locus_tag=OtCpg00420] "
        "[protein=ribulose-1,5-bisphosphate carboxylase/oxygenase large subunit] [location=1..1428]")
    assert acc == "CR954199.1" and is_rbcl(tags)
    assert not is_rbcl({"gene": "rbcS", "protein": "ribulose bisphosphate carboxylase small subunit"})
    lin = parse_taxonomy_xml(TAXON_XML)["70448"]
    assert lin == ("Eukaryota", "Archaeplastida", "Chlorophyta", "Chlorophyta_X", "Mamiellophyceae",
                   "Mamiellales", "Bathycoccaceae", "Ostreococcus", "Ostreococcus_tauri")


def test_fetch_rbcl_with_fake_ncbi():
    gene = "ATG" + "GCT" * 200 + "TAA"
    cds = (f">lcl|CR954199.1_cds_CAL1.1_1 [gene=rbcL] [protein=RuBisCO large subunit]\n{gene}\n"
           f">lcl|CR954199.1_cds_CAL2.1_2 [gene=psbA] [protein=photosystem II D1]\n{gene}\n"
           f">lcl|XX000001.1_cds_CAL3.1_1 [gene=rbcL]\nATGTAA\n")
    calls = []

    def fake(endpoint, params):
        calls.append((endpoint, params.get("db"), params.get("rettype")))
        assert params["email"] == "someone@example.org"
        if endpoint == "esearch.fcgi":
            return json.dumps({"esearchresult": {"count": "2", "webenv": "W", "querykey": "1"}}).encode()
        if endpoint == "esummary.fcgi":
            return json.dumps({"result": {"uids": ["1", "2"],
                                          "1": {"accessionversion": "CR954199.1", "taxid": 70448},
                                          "2": {"accessionversion": "XX000001.1", "taxid": 70448}}}).encode()
        if params.get("db") == "taxonomy":
            return TAXON_XML
        return cds.encode()

    recs = fetch_rbcl(NcbiClient(email="someone@example.org", fetch=fake), log=lambda *_: None)
    assert [(r[0], len(r[1]), r[2][-1]) for r in recs] == [("CR954199.1_rbcL1", len(gene), "Ostreococcus_tauri")]


# ---------------------------------------------------------------- bin summary

def _pl(lid, marker, lineage, novelty, ident=99.0, flags=()):
    return Placement(locus_id=lid, marker=marker, query_length=1700, best_identity=ident,
                     blast_lineage=lineage, novelty=novelty, flags=list(flags))


def _loc(lid, marker, cls):
    return Locus(bin="b", contig="c", start=1, end=1700, strand="+", seed_class=cls, marker=marker, seed="s",
                 seed_coverage=1.0, chain_bits=1000, runner_up_class=None, runner_up_bits=0, locus_id=lid)


GREEN = "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Bathycoccaceae;Ostreococcus"
STRAM = "Eukaryota;TSAR;Stramenopiles;Gyrista;Eustigmatophyceae;Eustigmatophyceae_X"
ANIMAL = "Eukaryota;Obazoa;Opisthokonta;Metazoa;Cnidaria;Anthozoa"


def test_summary_flags():
    loci = [_loc("n1", "18S", "18S_nuclear"), _loc("p1", "rbcL", "rbcL_plastid")]
    s = summarise_bin("b", loci, [_pl("n1", "18S", GREEN, "known_species"),
                                  _pl("p1", "rbcL", STRAM, "new_genus_candidate")])
    assert "nuclear_plastid_disagree" in s.flags and "marker_novelty_disagree" in s.flags
    assert s.photosynthetic_evidence

    s = summarise_bin("b", [_loc("n1", "18S", "18S_nuclear"), _loc("n2", "18S", "18S_nuclear")],
                      [_pl("n1", "18S", GREEN, "known_species"), _pl("n2", "18S", ANIMAL, "known_species", 98)])
    assert "multiple_18S_lineages" in s.flags and "no_plastid_marker" in s.flags
    assert s.nuclear_lineage == GREEN

    s = summarise_bin("b", [_loc("n1", "18S", "18S_nuclear")], [_pl("n1", "18S", ANIMAL, "known_species")])
    assert "host_animal" in s.flags


def test_rbcl_without_hit_does_not_hide_plastid_16s():
    """MK-1: an rbcL locus whose placement found no reference hit must not blank a good 16S call."""
    loci = [_loc("n1", "18S", "18S_nuclear"), _loc("p16", "16S_plastid", "16S_plastid"),
            _loc("prb", "rbcL", "rbcL_plastid")]
    no_hit = Placement(locus_id="prb", marker="rbcL", query_length=1400, flags=["no_full_length_hit"])
    s = summarise_bin("b", loci, [_pl("n1", "18S", GREEN, "known_species"),
                                  _pl("p16", "16S_plastid", STRAM, "known_species", 99.8), no_hit])
    assert s.plastid_lineage == STRAM and s.plastid_novelty == "known_species"
    assert s.plastid_best_identity == 99.8
    assert "nuclear_plastid_disagree" in s.flags and "rbcL_no_full_length_hit" in s.flags
    # an rbcL with a hit still wins over 16S
    s = summarise_bin("b", loci, [_pl("p16", "16S_plastid", STRAM, "known_species", 99.8),
                                  _pl("prb", "rbcL", GREEN, "new_species_candidate", 97.0)])
    assert s.plastid_lineage == GREEN
    # nothing hit: still reported from rbcL, as before
    s = summarise_bin("b", loci, [Placement(locus_id="p16", marker="16S_plastid", query_length=1500), no_hit])
    assert s.plastid_best_identity is None and s.plastid_novelty == no_hit.novelty


def test_bare_header_contig_is_named(tmp_path: Path):
    """MK-2: a bare '>' header used to crash extract_bin with IndexError."""
    from algae_markers.extract import _read_bin_contigs
    f = tmp_path / "b.fa"
    f.write_text(">NODE_1 len=8\nacgtacgt\n>\nGGGGCCCC\n>   \nTTTT\n", encoding="utf-8")
    with pytest.warns(UserWarning, match="no name"):
        contigs, names = _read_bin_contigs(f)
    assert contigs == {"c1": "ACGTACGT", "c2": "GGGGCCCC", "c3": "TTTT"}
    assert names == {"c1": "NODE_1", "c2": "unnamed_contig_2", "c3": "unnamed_contig_3"}


# ---------------------------------------------------------------- tools

def test_toolbox_tool_dir(tmp_path: Path):
    import os
    import stat

    exe = tmp_path / ("blastn.exe" if os.name == "nt" else "blastn")
    exe.write_text("")
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)
    assert Path(Toolbox(tmp_path).find("blastn")) == exe
    assert Toolbox(tmp_path / "nowhere").find("no_such_tool_xyz", required=False) is None


def test_blast_db_args_avoid_spaces(tmp_path: Path):
    cwd, name = blast_db_args(tmp_path / "dir with space" / "ref")
    assert " " not in name and cwd.name == "dir with space"


# ---------------------------------------------------------------- review fixes

def test_same_named_bins_from_different_folders_stay_separate(tmp_path):
    from algae_markers.pipeline import unique_bin_names
    a = tmp_path / "sample1" / "bin.1.fa"
    b = tmp_path / "sample2" / "bin.1.fa"
    c = tmp_path / "sample2" / "bin.2.fa"
    names = unique_bin_names([a, b, c])
    assert names[a] == "sample1_bin.1" and names[b] == "sample2_bin.1" and names[c] == "bin.2"
    with pytest.raises(ValueError):
        unique_bin_names([a, tmp_path / "x" / "sample1" / "bin.1.fa"])


@pytest.mark.parametrize("scale,raw,expected", [(100.0, 1, 0.01), (100.0, 95, 0.95), (1.0, 0.95, 0.95)])
def test_tree_support_scale_follows_tree_program(scale, raw, expected):
    from types import SimpleNamespace
    from algae_markers.place import tree_placement
    from algae_markers.taxonomy import RANKS
    full = lambda *xs: tuple(xs) + tuple(f"{xs[-1]}_{i}" for i in range(len(RANKS) - len(xs)))
    tax = {"r1": full("Eukaryota", "A", "B", "s1"), "r2": full("Eukaryota", "A", "B", "s2"),
           "r3": full("Eukaryota", "C", "D")}
    newick = f"((QUERY:0.01,(R1:0.01,R2:0.01){raw}:0.02){raw}:0.05,R3:0.3);"
    pl = Placement(locus_id="x", marker="18S", query_length=1800)
    tree_placement(newick, {"R1": "r1", "R2": "r2", "R3": "r3"}, SimpleNamespace(taxonomy=tax), pl,
                   support_scale=scale)
    assert pl.tree_support == expected


def test_scratch_refuses_spaces(tmp_path: Path, monkeypatch):
    from algae_markers import tools as t

    spaced = tmp_path / "has space"
    spaced.mkdir()
    monkeypatch.setattr(t, "_SCRATCH", None)
    monkeypatch.setenv("ALGAE_MARKERS_SCRATCH", str(spaced))
    with pytest.raises(t.ToolError, match="ALGAE_MARKERS_SCRATCH"):
        t.scratch_root()
    plain = tmp_path / "nospace"
    plain.mkdir()
    monkeypatch.setenv("ALGAE_MARKERS_SCRATCH", str(plain))
    assert t.scratch_root().parent == plain.resolve()
