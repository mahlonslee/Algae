"""Parsers, against snippets in each tool's real output format."""

import gzip

import pytest

from euk_qc.cli import main
from euk_qc.params import Params
from euk_qc.readers import (parse_header, read_busco_table, read_depth_table, read_fasta,
                            read_generic_markers, read_rrna, read_tiara)
from euk_qc.taxonomy import Taxonomy, lca, parse_lineage_string
from euk_qc.votes import build_votes, read_diamond


def test_header_depth_and_circularity():
    assert parse_header("k141_7 flag=1 multi=12.5 len=900") == (12.5, False)
    assert parse_header("NODE_3_length_5000_cov_44.2") == (44.2, False)
    assert parse_header("u12 depth=8 circular=true") == (8.0, True)
    assert parse_header("tig1 len=100 suggestCircular=yes") == (None, True)
    assert parse_header("plain") == (None, False)
    # opus_onephase solver names: a _circ token marks a closed circle
    assert parse_header("ns1circ0000_c0_len117400_circ") == (None, True)
    assert parse_header("b3_c2_len9000_circ_attached_depth_discordant") == (None, True)
    assert parse_header("b3_c2_len9000_circular_x") == (None, False)
    assert parse_header("b3_c2_len9000") == (None, False)


def test_fasta_gz_and_crlf(tmp_path):
    p = tmp_path / "x.fa.gz"
    with gzip.open(p, "wt", newline="") as fh:
        fh.write(">a depth=3\r\nAC\r\nGT\r\n>b\r\nTT\r\n")
    recs = list(read_fasta(p))
    assert [(r.id, r.seq, r.depth) for r in recs] == [("a", "ACGT", 3.0), ("b", "TT", None)]


def test_busco5_table(tmp_path):
    p = tmp_path / "full_table.tsv"
    p.write_text(
        "# BUSCO version is: 5.8.2\n"
        "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tOrthoDB url\tDescription\n"
        "100at2759\tComplete\tctg1\t10\t900\t+\t500\t300\turl\tdesc\n"
        "101at2759\tDuplicated\tctg1\t1000\t1900\t+\t500\t300\n"
        "101at2759\tDuplicated\tctg2\t10\t900\t-\t500\t300\n"
        "102at2759\tFragmented\tctg3\t10\t300\t+\t100\t80\n"
        "103at2759\tMissing\n")
    t = read_busco_table(p)
    assert t.markers == {"100at2759", "101at2759", "102at2759", "103at2759"}
    assert sum(h.complete for h in t.hits) == 3
    assert [h.contig for h in t.hits if not h.complete] == ["ctg3"]


def test_compleasm_busco_format_interspaced(tmp_path):
    p = tmp_path / "full_table_busco_format.tsv"
    p.write_text(
        "# compleasm version is: 0.2.7\n"
        "# The lineage dataset is: chlorophyta_odb12 (Creation date: x, number of genomes: 1, number of BUSCOs: 3)\n"
        "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\n"
        "1at3041\tComplete\tc1\t1\t100\t+\t1\t1\n"
        "2at3041\tInterspaced\tc2\t1\t100\t+\t1\t1\n"
        "3at3041\tMissing\n")
    t = read_busco_table(p)
    assert len(t.markers) == 3
    assert [h.complete for h in t.hits] == [True, False]


COMPLEASM_COLUMNS = ("Gene\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tIdentity\t"
                     "Fraction\tFrameshift events\tBest gene\tCodons\n")


def test_compleasm_full_table_takes_its_set_from_beside_it(tmp_path):
    # as compleasm 0.2.10 writes them: full_table.tsv has bare column names, and only the BUSCO-format
    # twin and the folder name the set. Without the set, no kept list or set check is applied
    d = tmp_path / "out" / "rhodophyta_odb12.2"
    d.mkdir(parents=True)
    t = d / "full_table.tsv"
    t.write_text(COMPLEASM_COLUMNS + "1at2763\tSingle\tc1\t1\t100\t+\t1\t1\t1\t1\t0\tx\t0\n")
    got = read_busco_table(t)
    assert (got.lineage, got.grader) == ("rhodophyta_odb12.2", "compleasm")
    twin = d / "full_table_busco_format.tsv"
    twin.write_text("# compleasm version is: 0.2.10\n# The lineage dataset is: rhodophyta_odb12 (Creation date: x, "
                    "number of genomes: 1, number of BUSCOs: 1)\n1at2763\tComplete\tc1\t1\t100\t+\t1\t1\n")
    assert read_busco_table(t).lineage == "rhodophyta_odb12"
    loose = tmp_path / "bin1.full_table.tsv"
    loose.write_text(t.read_text())
    assert read_busco_table(loose).lineage == ""


def test_generic_markers_with_list(tmp_path):
    p = tmp_path / "hits.tsv"
    p.write_text("marker\tcontig\tstart\tend\nA\tc1\t1\t10\nZ\tc1\t50\t90\n")
    t = read_generic_markers(p, {"A", "B", "C"})
    assert t.markers == {"A", "B", "C"}
    assert [h.marker for h in t.hits] == ["A"]


def test_tiara_with_probabilities(tmp_path):
    p = tmp_path / "out.txt"
    p.write_text("sequence_id\tclass_fst_stage\tclass_snd_stage\tarchaea\tbacteria\n"
                 "c1 some description\teukarya\tn/a\t0.1\t0.2\n"
                 "c2\torganelle\tplastid\t0\t0\n"
                 "c3\tprokarya\tn/a\t0\t0\n")
    t = read_tiara(p)
    assert t["c1"].first == "eukarya"
    assert (t["c2"].first, t["c2"].second) == ("organelle", "plastid")
    assert t["c3"].first == "prokarya"


def test_rrna_barrnap_and_tsv(tmp_path):
    g = tmp_path / "r.gff"
    g.write_text("##gff-version 3\n"
                 "c1\tbarrnap:0.9\trRNA\t1\t1800\t0\t+\t.\tName=18S_rRNA;product=18S ribosomal RNA\n"
                 "c1\tbarrnap:0.9\trRNA\t2000\t2150\t0\t+\t.\tName=5_8S_rRNA;product=5.8S ribosomal RNA\n"
                 "c2\tbarrnap:0.9\trRNA\t1\t1500\t0\t+\t.\tName=16S_rRNA;product=16S ribosomal RNA\n")
    assert read_rrna(g) == {"c1": {"18S", "5.8S"}, "c2": {"16S"}}
    t = tmp_path / "r.tsv"
    t.write_text("contig\ttype\nc9\t28S\n")
    assert read_rrna(t) == {"c9": {"28S"}}


def test_depth_table_jgi(tmp_path):
    p = tmp_path / "depth.txt"
    p.write_text("contigName\tcontigLen\ttotalAvgDepth\ts1.bam\ts1.bam-var\nc1\t1000\t12.5\t12.5\t3\n")
    assert read_depth_table(p) == {"c1": 12.5}


def _taxdump(tmp_path):
    nodes = [  # taxid, parent, rank
        ("1", "1", "no rank"), ("131567", "1", "no rank"), ("2759", "131567", "superkingdom"),
        ("33090", "2759", "kingdom"), ("3041", "33090", "phylum"), ("35493", "33090", "phylum"),
        ("3193", "35493", "clade"), ("3702", "3193", "species"), ("3055", "3041", "species"),
        ("2", "131567", "superkingdom"),
    ]
    names = {"1": "root", "131567": "cellular organisms", "2759": "Eukaryota", "33090": "Viridiplantae",
             "3041": "Chlorophyta", "35493": "Streptophyta", "3193": "Embryophyta",
             "3702": "Arabidopsis thaliana", "3055": "Chlamydomonas reinhardtii", "2": "Bacteria"}
    (tmp_path / "nodes.dmp").write_text("".join(f"{t}\t|\t{p}\t|\t{r}\t|\t\t|\n" for t, p, r in nodes))
    (tmp_path / "names.dmp").write_text(
        "".join(f"{t}\t|\t{n}\t|\t\t|\tscientific name\t|\n" for t, n in names.items())
        + "3702\t|\tthale cress\t|\t\t|\tgenbank common name\t|\n")
    return Taxonomy.from_ncbi_taxdump(tmp_path / "nodes.dmp", tmp_path / "names.dmp")


def test_ncbi_taxdump_lineage_and_lca(tmp_path):
    tax = _taxdump(tmp_path)
    tax.prepare(["3702", "3055"])
    at = tax.lineage("3702")
    cr = tax.lineage("3055")
    assert at.at("domain") == "Eukaryota" and at.at("phylum") == "Streptophyta"
    assert at.at("species") == "Arabidopsis thaliana"
    assert "Embryophyta" in at.clades
    both = lca([at, cr])
    assert both.at("kingdom") == "Viridiplantae" and both.at("phylum") is None
    assert "Embryophyta" not in both.clades
    assert tax.lineage("999") is None


def test_lineage_string_unranked_tokens():
    lin = parse_lineage_string("d__Eukaryota;k__Viridiplantae;p__Streptophyta;Embryophyta;c__Magnoliopsida")
    assert lin.at("class") == "Magnoliopsida"
    assert "Embryophyta" in lin.clades


def test_blastp_protein_ids_map_to_contigs(tmp_path):
    tax = Taxonomy.from_lineage_tsv(_lin(tmp_path))
    p = tmp_path / "d.tsv"
    p.write_text("ctgA_1\tsubjX\t60\t200\t1\t200\t1e-20\t150\t\n"
                 "ctgA_2\tsubjX\t60\t200\t1\t200\t1e-20\t150\t\n"
                 "T1|ctgB|+|10|200\tsubjX\t60\t200\t1\t200\t1e-20\t150\t\n"
                 "other_1\tsubjX\t60\t200\t1\t200\t1e-20\t150\t\n")
    raw = read_diamond(p, {"ctgA", "ctgB"})
    assert set(raw) == {"ctgA", "ctgB"}
    votes = build_votes(raw, tax, Params())
    assert votes["ctgA"].n_loci == 2
    assert votes["ctgA"].lineage.at("phylum") == "Chlorophyta"


def test_blastx_hits_cluster_into_loci(tmp_path):
    tax = Taxonomy.from_lineage_tsv(_lin(tmp_path))
    p = tmp_path / "d.tsv"
    p.write_text("c1\tsubjX\t60\t200\t100\t700\t1e-20\t150\t\n"
                 "c1\tsubjX\t60\t200\t120\t690\t1e-20\t140\t\n"      # same locus
                 "c1\tsubjX\t60\t200\t5000\t5600\t1e-20\t150\t\n")   # second locus
    votes = build_votes(read_diamond(p, {"c1"}), tax, Params())
    assert votes["c1"].n_loci == 2


def test_staxids_column_used_when_present(tmp_path):
    tax = _taxdump(tmp_path)
    p = tmp_path / "d.tsv"
    p.write_text("c1\tWP_1\t90\t200\t1\t600\t1e-20\t150\t3702;3055\n")
    votes = build_votes(read_diamond(p, {"c1"}), tax, Params())
    assert votes["c1"].lineage.at("phylum") == "Streptophyta"


def _lin(tmp_path):
    p = tmp_path / "lin.tsv"
    p.write_text("subjX\td__Eukaryota;k__Viridiplantae;p__Chlorophyta\n")
    return p


def test_params_reject_unknown_keys(tmp_path):
    p = tmp_path / "c.json"
    p.write_text('{"mq_completeness": 40, "nonsense": 1}')
    with pytest.raises(ValueError):
        Params.from_json(p)
    p.write_text('{"mq_completeness": 40}')
    assert Params.from_json(p).mq_completeness == 40


def test_commands_subcommand(capsys):
    assert main(["commands", "--bin", "b.fa"]) == 0
    out = capsys.readouterr().out
    assert "diamond blastx -q b.fa" in out and "tiara -i b.fa" in out


def test_marker_subset_grades_hold_out_half(tmp_path):
    from conftest import clean_alga
    s = clean_alga(completeness=60)
    s.write(tmp_path)
    subset = tmp_path / "subset.txt"
    subset.write_text("\n".join(f"m{i:04d}" for i in range(0, 100, 2)) + "\n")
    out = tmp_path / "o"
    assert main(["run", "--bins", str(tmp_path / "bins"), "--out", str(out),
                 "--markers", str(tmp_path / "full_table.tsv"), "--marker-subset", str(subset),
                 "--tiara", str(tmp_path / "tiara.txt")]) == 0
    import json
    r = json.loads((out / "bin1.qc.json").read_text())
    assert r["markers"]["markers_total"] == 50
    assert r["markers"]["completeness"] == 60.0
