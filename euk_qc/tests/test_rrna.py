"""scan-rrna (blastn rRNA finder), link-rrna (rDNA outside the bins) and the HQ rule."""

from __future__ import annotations

import gzip
import json
import random
import shutil
from pathlib import Path

import pytest

from conftest import clean_alga
from euk_qc import link as lk
from euk_qc import rrna as rr
from euk_qc.cli import main
from euk_qc.readers import read_rrna

HAVE_BLAST = bool(shutil.which("blastn") and shutil.which("makeblastdb"))
needs_blast = pytest.mark.skipif(not HAVE_BLAST, reason="BLAST+ (blastn, makeblastdb) not on PATH")


def hit(seed, contig, qs, qe, lo, hi, bits, qlen, pident=95.0, strand="+"):
    ss, se = (lo, hi) if strand == "+" else (hi, lo)
    return "\t".join(map(str, (seed, contig, pident, qe - qs + 1, qs, qe, ss, se, 1e-50, bits, qlen, 10_000)))


def call(lines, lengths=None, **kw):
    hits = rr.parse_hits("\n".join(lines))
    return rr.call_loci(hits, lengths or {}, rr.ScanParams(**kw))


# --------------------------------------------------------------------------- calling, no BLAST

def test_rdna_unit_splits_into_18s_58s_28s():
    loci = call([
        hit("18S_nuclear__a", "c1", 1, 1800, 1001, 2800, 3000, 1800),
        hit("16S_bacteria__b", "c1", 50, 1400, 1050, 2400, 900, 1500),
        hit("5.8S_nuclear__c", "c1", 1, 155, 3101, 3255, 250, 155),
        hit("28S_nuclear__d", "c1", 1, 3400, 3501, 6900, 5000, 3400),
        hit("23S_bacteria__e", "c1", 100, 2500, 3600, 6000, 600, 2900),
    ], {"c1": 8000})
    got = {(l.type, l.counted) for l in loci}
    assert got == {("18S", True), ("5.8S", True), ("28S", True)}
    s18 = next(l for l in loci if l.type == "18S")
    assert s18.runner_up_class == "16S_bacteria" and s18.seed_coverage == 1.0


def test_bacterial_operon_is_not_a_nuclear_rrna():
    # euk 18S seeds hit a bacterial 16S too (barrnap --kingdom euk calls these 18S, partial)
    loci = call([
        hit("16S_bacteria__b", "c2", 1, 1500, 1, 1500, 2600, 1500),
        hit("18S_nuclear__a", "c2", 1, 1700, 1, 1450, 700, 1800),
        hit("23S_bacteria__e", "c2", 1, 2900, 1801, 4700, 5200, 2900),
        hit("28S_nuclear__d", "c2", 200, 1400, 2000, 3200, 400, 3400),
    ], {"c2": 5000})
    assert {l.type for l in loci} == {"16S", "23S"}
    assert not any(l.counted for l in loci)


def test_coverage_margin_and_length_rules():
    loci = call([hit("18S_nuclear__a", "c3", 1, 300, 1, 300, 500, 1800)], {"c3": 300})
    assert loci[0].type == "18S" and not loci[0].counted          # 17% of the seed < 25%
    loci = call([hit("18S_nuclear__a", "c3", 1, 600, 1, 600, 1000, 1800),
                 hit("16S_bacteria__b", "c3", 1, 600, 1, 600, 950, 1500)], {"c3": 600})
    assert loci[0].type == "18S" and not loci[0].counted          # margin 1.05 < 1.10
    loci = call([hit("18S_nuclear__a", "c3", 1, 600, 1, 600, 1000, 1800)], {"c3": 600},
                min_seed_coverage=0.4)
    assert not loci[0].counted


def test_short_repeat_hitting_many_seed_places_is_counted_once():
    # a telomere-like repeat at a contig end matched by many parts of a 28S seed
    lines = [hit("28S_nuclear__d", "c4", q, q + 49, 1, 50, 90, 3400) for q in range(1, 3000, 100)]
    loci = call(lines, {"c4": 2000})
    assert len(loci) == 1 and loci[0].bits == 90 and not loci[0].counted


def test_opposite_strands_over_one_stretch_keep_the_stronger():
    loci = call([hit("18S_nuclear__a", "c5", 1, 1800, 1, 1800, 3000, 1800),
                 hit("28S_nuclear__d", "c5", 1, 300, 100, 400, 200, 3400, strand="-")], {"c5": 1800})
    assert [l.type for l in loci] == ["18S"]


def test_outputs_and_reader_take_only_counted_rows(tmp_path):
    loci = call([hit("18S_nuclear__a", "c1", 1, 1800, 1, 1800, 3000, 1800),
                 hit("28S_nuclear__d", "c9", 1, 200, 1, 200, 300, 3400),
                 hit("23S_bacteria__e", "c7", 1, 2900, 1, 2900, 5000, 2900)],
                {"c1": 1800, "c9": 200, "c7": 2900})
    rr.write_tsv(loci, tmp_path / "rrna.tsv")
    rr.write_gff(loci, tmp_path / "rrna.gff3")
    assert read_rrna(tmp_path / "rrna.tsv") == {"c1": {"18S"}}
    assert rr.read_counted(tmp_path / "rrna.tsv") == {"c1": {"18S"}}
    gff = read_rrna(tmp_path / "rrna.gff3")      # barrnap-style: decoys are typed 23S, not counted
    assert gff == {"c1": {"18S"}, "c7": {"23S"}}


# An ADP/ATP carrier protein gene (reverse strand). It sat inside the 28S seed RF02543
# QGOO02012141.1, so carrier genes were reported as 28S.
CARRIER_GENE = (
    "ATGTGTACTTCTTGATCTCATCGTACAAGACAAGCACAAAGGCGCCACCCATGCCTCTGAGAACGTTGGACCATGCGCCCTTGAAAAAAGCCTTGCTCCC"
    "TTCATCTCGCGCGATCTTCCGCCAGCAGTCAAGCATGCCTGTGTACATGATATTAGTTCCTTTGAGTCCAGACTGCATCATCATACGATGGCGAACCGTG"
    "TCAAAAGGATAGGAAGTCAGGCCAGCGACAGCAGTGACAGACTGTGCAATCATCCAGCTGATGAAGATGTGAGTATTCTTGGGATCTGGGAGCATTCCCT"
    "TTGCAGTGTCATAGATACCAAAGTAGGCAGCTCGGTAGATGATAATGCCCTGTACTGACACATTAAAGCCTTGGTACAGGCCCTTAATCCCATCAGATTT"
    "GTAGATCTTAACCAGGCAGTCACCAAGGCCTTTGAATTCCCTTTCAGCTCCAGCTTTGCCCACATCAGCTGCTAGACGGGTACCAGCAAAATCAAGAGGG"
    "TACACAAAGCACAAGGATGTAGCCCCAGCGGCACCACCTGATGCCAGGTTCCCTACAAAGTAGCACCAGAACTGGGTCCTCTTGTCCACACCACCCAGAA"
    "AGATCTGCTTGTATTTATCTTTGAAGGCAAAGTTGAGAGCCTGGGTGGGGAAGTATCTGATGACATTGGCCAGGTTCCCACACCAGAAGGACAGGACTCC"
    "CTGTTCCTTGGGGATATGAACCACACAGTCTATGATGCCCTTGTATTGCTTATCTGTTGTGATTTGCTTGCTGGCATGCTGCACCTGCAGAAGCAGCTTG"
    "ACCCTCTCGATGGGTGCTACCGCCATCTTGGAGATGGCTGCGGCCACTCCACCGGCCAAGAAGTCCTTGGCGAAGGACACAGCAGCATCTGTCATGTTGA"
    "AAGCAAAGAAAGAAGAGGGAGGCGACTGCAGGACAGGACTTGGTTGGCAACCTGCTTTGACTCCCAGGCTCAA")


def test_no_seed_holds_the_carrier_gene():
    k = 24
    words = {CARRIER_GENE[i:i + k] for i in range(len(CARRIER_GENE) - k + 1)}
    for name, seq in rr.iter_fasta([rr.SEED_FILE]):
        assert not any(seq[i:i + k] in words for i in range(len(seq) - k + 1)), name


@needs_blast
def test_a_carrier_protein_gene_is_not_a_28s(tmp_path):
    # with the old seed this contig held a counted 28S (27% of the seed), enough for HQ
    rng = random.Random(5)
    flank = lambda: "".join(rng.choices("ACGT", k=1500))
    fa = tmp_path / "bin.fa"
    fa.write_text(f">c1\n{flank()}{CARRIER_GENE}{flank()}\n")
    assert rr.scan([fa], tmp_path / "out") == []


def test_seed_panel_has_every_class():
    with gzip.open(rr.SEED_FILE, "rt") as fh:
        classes = {line[1:].split("__")[0] for line in fh if line.startswith(">")}
    assert set(rr.CLASS_TYPES) == classes


# --------------------------------------------------------------------------- HQ rule

def _rrna_tsv(root, rows):
    p = root / "rrna.tsv"
    p.write_text("\t".join(rr.TSV_COLUMNS) + "\n" + "".join(
        "\t".join(str(r.get(c, "")) for c in rr.TSV_COLUMNS) + "\n" for r in rows))
    return p


def _links_tsv(root, rows):
    p = root / "rrna_links.tsv"
    lk.write_links(rows, p)
    return p


def test_hq_from_scan_rrna_table(tmp_root):
    p = _rrna_tsv(tmp_root, [{"contig": "alg_0", "type": "18S", "counted": True},
                             {"contig": "alg_1", "type": "28S", "counted": False}])
    r = clean_alga(completeness=95).run(tmp_root, "--rrna", str(p))
    assert r["tier"] == "HQ" and r["nuclear_rrna"] == ["18S"]


def test_types_from_two_rrna_files_add_up(tmp_root):
    # the second file used to replace the first one's types for a contig named in both
    a, b = tmp_root / "a.tsv", tmp_root / "b.tsv"
    a.write_text("alg_0\t18S\n")
    b.write_text("alg_0\t5.8S\n")
    r = clean_alga(completeness=95).run(tmp_root / "r", "--rrna", str(a), str(b))
    assert r["nuclear_rrna"] == ["18S", "5.8S"] and r["tier"] == "HQ"


def test_58s_alone_is_not_enough_for_hq(tmp_root):
    p = _rrna_tsv(tmp_root, [{"contig": "alg_0", "type": "5.8S", "counted": True}])
    r = clean_alga(completeness=95).run(tmp_root, "--rrna", str(p))
    assert r["tier"] == "MQ" and r["nuclear_rrna"] == ["5.8S"]
    assert any("18S/28S" in x for x in r["reasons"])


def test_rrna_on_a_removed_contig_does_not_count(tmp_root):
    s = clean_alga(completeness=95)
    s.contig("bac_0", 300_000, 12.0, taxon="ecoli", tiara=("bacteria", "n/a"), pident=90.0)
    p = _rrna_tsv(tmp_root, [{"contig": "bac_0", "type": "18S", "counted": True}])
    r = s.run(tmp_root, "--rrna", str(p))
    assert r["_contigs"]["bac_0"] == "prokaryote" and r["tier"] == "MQ"


def test_linked_array_gives_hq_and_can_be_switched_off(tmp_root):
    row = {"component": "rdna1", "rrna_types": "18S,5.8S,28S", "bin": "bin1", "status": "linked",
           "contact_weight": 12, "share": 1.0}
    links = _links_tsv(tmp_root, [row, {**row, "component": "rdna2", "bin": "bin9"},
                                  {**row, "component": "rdna3", "status": "ambiguous"}])
    r = clean_alga(completeness=95).run(tmp_root, "--rrna-links", str(links))
    assert r["tier"] == "HQ"
    assert r["nuclear_rrna"] == [] and r["nuclear_rrna_linked"] == ["18S", "28S", "5.8S"]
    assert [x["component"] for x in r["rrna_links"]] == ["rdna1"]
    summary = (r["_out"] / "summary.tsv").read_text().splitlines()
    head, row1 = summary[0].split("\t"), summary[1].split("\t")
    assert row1[head.index("nuclear_rrna_linked")] == "18S,28S,5.8S"

    cfg = tmp_root / "cfg.json"
    cfg.write_text(json.dumps({"hq_accepts_linked_rrna": False}))
    r = clean_alga(completeness=95).run(tmp_root / "off", "--rrna-links", str(links), "--config", str(cfg))
    assert r["tier"] == "MQ"


def test_weak_or_ambiguous_links_do_not_count(tmp_root):
    links = _links_tsv(tmp_root, [{"component": "rdna1", "rrna_types": "18S", "bin": "bin1",
                                   "status": s} for s in ("weak", "ambiguous", "unlinked")])
    assert clean_alga(completeness=95).run(tmp_root, "--rrna-links", str(links))["tier"] == "MQ"


# --------------------------------------------------------------------------- link-rrna, no BLAST

def _graph(root: Path, *, extra_pairs=()):
    """A toy assembly: bin A = unitigs 1-2-3, bin B = 10-11; an unbinned rDNA unit
    (unitig 50: 18S..28S, unitig 51: IGS spacer) hangs off unitig 3 of A, with read
    pairs into A; an unbinned 18S (unitig 60) touches nothing; unitig 70 (28S) sits
    between A and B."""
    g = root / "graph"
    g.mkdir(parents=True)
    rng = random.Random(3)
    seq = lambda n: "".join(rng.choices("ACGT", k=n))
    S = {1: 5000, 2: 4000, 3: 3000, 10: 6000, 11: 2000, 50: 6500, 51: 900, 60: 1900, 70: 3500, 80: 400}
    L = [(1, 2), (2, 3), (3, 50), (50, 51), (51, 50), (10, 11), (70, 2), (70, 10), (80, 11)]
    with open(g / "unitig_graph.gfa", "w") as fh:
        fh.write("H\tVN:Z:1.0\n")
        for u, n in S.items():
            fh.write(f"S\t{u}\t{seq(n)}\n")
        for a, b in L:
            fh.write(f"L\t{a}\t+\t{b}\t+\t90M\n")
    with open(g / "unitig_links.tsv", "w") as fh:
        fh.write("u_a\tside_a\tu_b\tside_b\tlinks_s0\tpe95_s0\n")
        for a, b, n in [(50, 1, 4), (51, 2, 3), *extra_pairs]:
            fh.write(f"u{a}\t1\tu{b}\t0\t{n}\t{n}\n")
    with open(g / "unitig_prof.tsv", "w") as fh:
        fh.write("unitig_id\tlen\tkmer_cov\n")
        for u, n in S.items():
            fh.write(f"u{u}\t{n}\t{3000.0 if u in (50, 51, 60, 70) else 30.0}\n")
    paths = root / "contigs.paths.tsv"
    paths.write_text("binA_c0_len12000\t1+:5000:30.0:*,2+:4000:31.0:*,3+:3000:29.0:*\n"
                     "binB_c0_len8000\t10+:6000:12.0:*,11-:2000:12.0:*\n")
    hits = root / "hits.tsv"
    hits.write_text("\n".join([
        hit("18S_nuclear__a", "u50", 1, 1800, 101, 1900, 3000, 1800),
        hit("5.8S_nuclear__c", "u50", 1, 155, 2201, 2355, 250, 155),
        hit("28S_nuclear__d", "u50", 1, 3400, 2601, 6000, 5000, 3400),
        hit("18S_nuclear__a", "u60", 1, 1800, 51, 1850, 3000, 1800),
        hit("28S_nuclear__d", "u70", 1, 3400, 51, 3450, 5000, 3400),
    ]) + "\n")
    return g, paths, hits


def test_link_rrna_ties_the_array_to_its_bin(tmp_path):
    g, paths, hits = _graph(tmp_path)
    rows = lk.link(g, [paths], tmp_path / "out", hits_tsv=hits)
    by = {r["rrna_unitigs"]: r for r in rows}
    a = by["u50"]
    assert a["status"] == "linked" and a["bin"] == "binA" and a["rrna_types"] == "18S,5.8S,28S"
    assert a["component_unitigs"] == 2                       # the IGS unitig 51 joined
    assert a["gfa_edges"] == 1 and a["read_pairs"] == 7.0    # 3->50 edge; 4 + 3 pairs
    assert a["copies_estimate"] == 100.0                     # 3000x over the bin's 30x
    assert by["u60"]["status"] == "unlinked" and by["u60"]["bin"] == ""
    assert by["u70"]["status"] == "ambiguous"                # one edge into A, one into B
    links = lk.read_links(tmp_path / "out" / "rrna_links.tsv")
    assert list(links) == ["binA"] and links["binA"][0]["rrna_types"] == "18S,5.8S,28S"
    fa = (tmp_path / "out" / lk.LINKED_18S).read_text().splitlines()
    assert fa[0] == ">binA|rdna1|u50" and len(fa[1]) == 6500 and len(fa) == 2   # only the linked 18S


def test_component_does_not_depend_on_neighbour_order():
    # R1-a-b-c is three hops, R1-x-R2-c one hop from R2, so d and e are within three hops of an
    # rRNA unitig whichever way the walk goes first. Lists fix the order a set would give at random
    edges = [("R1", "a"), ("a", "b"), ("b", "c"), ("R1", "x"), ("x", "R2"), ("R2", "c"), ("c", "d"), ("d", "e")]
    for flip in (False, True):
        adj = {}
        for a, b in edges:
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
        if flip:
            adj = {u: vs[::-1] for u, vs in adj.items()}
        assert lk.components({"R1", "R2"}, adj, {}, 3) == [{"R1", "R2", "a", "b", "c", "d", "e", "x"}]


def test_link_rrna_read_pairs_can_outvote_a_stray_edge(tmp_path):
    g, paths, hits = _graph(tmp_path, extra_pairs=[(70, 1, 20)])
    rows = {r["rrna_unitigs"]: r for r in lk.link(g, [paths], tmp_path / "out", hits_tsv=hits)}
    assert rows["u70"]["status"] == "linked" and rows["u70"]["bin"] == "binA"
    assert rows["u70"]["other_bins"] == "binB:2"


def test_link_rrna_cli_and_binned_unitigs_are_not_rescanned(tmp_path):
    g, paths, hits = _graph(tmp_path)
    out = tmp_path / "cli"
    assert main(["link-rrna", "--graph", str(g), "--paths", str(paths), "--out", str(out),
                 "--hits", str(hits)]) == 0
    assert (out / "rrna_links.tsv").is_file() and (out / "params.json").is_file()
    seqs, _ = lk.read_gfa(g / "unitig_graph.gfa", 80, {"1", "2", "3", "10", "11"})
    assert set(seqs) == {"50", "51", "60", "70", "80"}


# --------------------------------------------------------------------------- with BLAST

def _seed(prefix):
    with gzip.open(rr.SEED_FILE, "rt") as fh:
        name, seq = None, []
        for line in fh:
            if line.startswith(">"):
                if name and name.startswith(prefix):
                    return "".join(seq)
                name, seq = line[1:].strip(), []
            else:
                seq.append(line.strip())
    return "".join(seq) if name and name.startswith(prefix) else None


def _mutate(s, rate, rng):
    return "".join(rng.choice("ACGT".replace(c, "")) if rng.random() < rate else c for c in s)


@needs_blast
def test_scan_rrna_end_to_end(tmp_path):
    rng = random.Random(7)
    flank = lambda n: "".join(rng.choices("ACGT", k=n))
    s18 = _seed("18S_nuclear__")
    s58 = _seed("5.8S_nuclear__")
    s28 = _seed("28S_nuclear__")
    b16 = _seed("16S_bacteria__")
    b23 = _seed("23S_bacteria__")
    unit = flank(2000) + _mutate(s18, 0.04, rng) + flank(250) + _mutate(s58, 0.04, rng) + flank(250) \
        + _mutate(s28, 0.04, rng) + flank(2000)
    operon = flank(1500) + _mutate(b16, 0.04, rng) + flank(300) + _mutate(b23, 0.04, rng) + flank(1500)
    bins = tmp_path / "bins"
    bins.mkdir()
    (bins / "bin1.fa").write_text(f">rdna_contig\n{unit}\n>plain\n{flank(20000)}\n")
    (bins / "bin2.fa").write_text(f">bact_contig\n{operon}\n")
    out = tmp_path / "scan"
    assert main(["scan-rrna", "--bins", str(bins), "--out", str(out), "--threads", "2"]) == 0
    got = read_rrna(out / "rrna.tsv")
    assert got == {"rdna_contig": {"18S", "5.8S", "28S"}}
    rows = (out / "rrna.tsv").read_text().splitlines()
    assert any("\t23S\tprokaryote\t" in r for r in rows) and any("\t16S\tprokaryote\t" in r for r in rows)
