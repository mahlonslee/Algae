import json
import random


from genome_ani.catalog import build_catalog, choose, no_species_name, report_row, species_key
from genome_ani.cli import main
from genome_ani.db import Database, read_tsv, sketch_dir

from conftest import fragment, mutate, rand_seq, report, write_fasta


def test_species_key():
    assert species_key("Chlamydomonas reinhardtii") == "Chlamydomonas reinhardtii"
    assert species_key("Chlamydomonas reinhardtii CC-503") == "Chlamydomonas reinhardtii"
    assert species_key("Chlorella sp. A99") == "Chlorella sp. A99"
    assert species_key("Chlorella sp.", "NC64A") == "Chlorella sp. NC64A"
    assert species_key("uncultured Chlorophyta") == "uncultured Chlorophyta"
    assert species_key("Symbiodiniaceae") == "Symbiodiniaceae"


def test_choose_one_per_species():
    rows = [report_row(r, "Chlorophyta") for r in [
        report("GCA_1.1", "Chlorella vulgaris", level="Contig", n50=5000),
        report("GCA_2.1", "Chlorella vulgaris UTEX", level="Chromosome", n50=900),
        report("GCF_3.1", "Ostreococcus tauri", category="representative genome", level="Scaffold"),
        report("GCA_3.2", "Ostreococcus tauri", level="Complete Genome", paired="GCF_3.1"),
        report("GCA_4.1", "Chlorella sp.", strain="A1"),
        report("GCA_5.1", "Chlorella sp.", strain="B2"),
        report("GCA_6.1", "Huge alga", bp=20_000_000_000),
    ]]
    chosen = choose(rows, max_gb=10)
    ids = {r["id"] for r in chosen}
    # a chromosome-level assembly beats a contig one; RefSeq representative beats its GenBank copy
    assert ids == {"GCA_2.1", "GCF_3.1", "GCA_4.1", "GCA_5.1"}
    why = {r["id"]: r["chosen"] for r in rows}
    assert why["GCA_3.2"].startswith("no: RefSeq copy")
    assert why["GCA_1.1"].startswith("no: another assembly")
    assert why["GCA_6.1"].startswith("no: larger than")
    assert len(choose([dict(r) for r in rows], per_species=False)) == 6


def test_catalog_pages_groups_and_missing(fake_ncbi, tmp_path):
    fake_ncbi.reports = {
        "Bacillariophyta": [report("GCA_10.1", "Phaeodactylum tricornutum", level="Chromosome"),
                            report("GCA_11.1", "Thalassiosira pseudonana", camel=True)],
        "Ochrophyta": [report("GCA_10.1", "Phaeodactylum tricornutum", level="Chromosome"),
                       report("GCA_12.1", "Nannochloropsis gaditana"),
                       report("GCA_13.1", "Nannochloropsis gaditana", level="Contig")],
    }
    s = build_catalog(tmp_path, ["Bacillariophyta", "Ochrophyta", "Nonsensea", "Ambiguea"], api=fake_ncbi.url)
    assert s["assemblies"] == 4 and s["chosen"] == 3 and s["taxa_not_found"] == ["Nonsensea", "Ambiguea"]
    rows = {r["id"]: r for r in read_tsv(tmp_path / "catalog.tsv")}
    # a diatom listed under both groups keeps the more specific one
    assert rows["GCA_10.1"]["group"] == "Bacillariophyta"
    # camelCase answers read the same
    assert rows["GCA_11.1"]["organism"] == "Thalassiosira pseudonana" and rows["GCA_11.1"]["bp"] == "100000"
    assert set(rows) == {"GCA_10.1", "GCA_11.1", "GCA_12.1"}
    # paged: three reports at two per page took two requests
    assert sum("Ochrophyta" in c for c in fake_ncbi.calls) == 2
    allrows = read_tsv(tmp_path / "catalog_all.tsv")
    assert any(r["id"] == "GCA_13.1" and r["chosen"].startswith("no:") for r in allrows)
    assert json.loads((tmp_path / "catalog.json").read_text())["taxa_not_found"] == ["Nonsensea", "Ambiguea"]


def test_fetch_sketch_resume_and_search(fake_ncbi, tmp_path, capsys, monkeypatch):
    rng = random.Random(5)
    a, b, c = (rand_seq(rng, 300_000) for _ in range(3))
    fake_ncbi.genomes = {"GCA_20.1": fragment(rng, a, 50_000, 100_000), "GCA_21.1": [b],
                         "GCA_22.1": [c]}
    fake_ncbi.reports = {"Chlorophyta": [report("GCA_20.1", "Chlorella testensis"),
                                         report("GCA_21.1", "Ostreococcus fakeus"),
                                         report("GCA_22.1", "Micromonas brokenensis")]}
    fake_ncbi.fail = {"GCA_22.1": 500}
    db = tmp_path / "db"
    assert main(["catalog", "--db", str(db), "--taxon", "Chlorophyta", "--api", fake_ncbi.url]) == 0
    # one download keeps failing: reported, the rest is sketched and indexed
    import genome_ani.catalog as cat
    monkeypatch.setattr(cat.time, "sleep", lambda s: None)
    # a RAM budget smaller than one genome: they are sketched one at a time, all the same
    assert main(["fetch", "--db", str(db), "--api", fake_ncbi.url, "--threads", "2",
                 "--max-sketch-gb", "0.0001"]) == 1
    assert sorted(p.name for p in sketch_dir(db).glob("*.gsk")) == ["GCA_20.1.gsk", "GCA_21.1.gsk"]
    assert [r["id"] for r in read_tsv(db / "fetch_failures.tsv")] == ["GCA_22.1"]
    assert not list((db / "downloads").iterdir())   # zips removed once sketched
    with Database(db) as d:
        assert [g.id for g in d.genomes] == ["GCA_20.1", "GCA_21.1"]
        assert d.genomes[0].organism == "Chlorella testensis" and d.genomes[0].group == "Chlorophyta"
        assert d.genomes[0].bp == 300_000
    # run again once NCBI answers: only the missing genome is downloaded
    fake_ncbi.fail = {}
    n = len(fake_ncbi.calls)
    assert main(["fetch", "--db", str(db), "--api", fake_ncbi.url]) == 0
    assert [c for c in fake_ncbi.calls[n:] if "download" in c] and \
        all("GCA_22.1" in c for c in fake_ncbi.calls[n:] if "download" in c)
    with Database(db) as d:
        assert len(d) == 3
    capsys.readouterr()
    write_fasta(tmp_path / "bin1.fa", fragment(rng, mutate(rng, a, 0.02)))
    assert main(["search", "--db", str(db), "--bins", str(tmp_path / "bin1.fa"), "--out", str(tmp_path / "o")]) == 0
    row = read_tsv(tmp_path / "o" / "ani.tsv")[0]
    assert row["best_ref"] == "GCA_20.1" and row["call"] == "known_species" and abs(float(row["ani"]) - 98) < 0.6


def test_fetch_retries_a_bad_zip(fake_ncbi, tmp_path):
    rng = random.Random(6)
    fake_ncbi.genomes = {"GCA_30.1": [rand_seq(rng, 50_000)]}
    fake_ncbi.reports = {"Rhodophyta": [report("GCA_30.1", "Porphyra fakea")]}
    db = tmp_path / "db"
    build_catalog(db, ["Rhodophyta"], api=fake_ncbi.url)
    (db / "downloads").mkdir()
    (db / "downloads" / "GCA_30.1.zip").write_bytes(b"PK\x03\x04 not really a zip")
    assert main(["fetch", "--db", str(db), "--api", fake_ncbi.url]) == 0
    assert (sketch_dir(db) / "GCA_30.1.gsk").exists()


def test_add_local(tmp_path, genomes):
    db = tmp_path / "db"
    src = tmp_path / "phycocosm"
    src.mkdir()
    import shutil
    shutil.copy(genomes["refA"], src / "Chlva1.fa")
    shutil.copy(genomes["refB"], src / "Tara_SMAG_7.fa")
    (tmp_path / "t.tsv").write_text("path\tid\torganism\tgroup\tsource\n"
                                    "Chlva1.fa\tJGI_Chlva1\tChlorella vulgaris\tChlorophyta\tPhycoCosm\n")
    assert main(["add", "--db", str(db), "--fasta", str(src), "--table", str(tmp_path / "t.tsv"),
                 "--group", "Tara SMAG", "--source", "Tara"]) == 0
    with Database(db) as d:
        g = {x.id: x for x in d.genomes}
        assert g["JGI_Chlva1"].organism == "Chlorella vulgaris" and g["JGI_Chlva1"].source == "PhycoCosm"
        assert g["Tara_SMAG_7"].group == "Tara SMAG" and g["Tara_SMAG_7"].source == "Tara"
    # again: nothing to do
    assert main(["add", "--db", str(db), "--fasta", str(src)]) == 0


def test_report_row_keeps_ncbi_atypical_reasons():
    from genome_ani.catalog import report_row
    r = report("GCA_20.1", "Tetraselmis sundarbana")
    r["assembly_info"]["atypical"] = {"is_atypical": True, "warnings": ["contaminated", "fragmented assembly"]}
    row = report_row(r, "Chlorophyta")
    assert row["atypical"] == "yes" and row["atypical_reasons"] == "contaminated; fragmented assembly"
    camel = report("GCA_21.1", "Chlorella sp.", camel=True)
    camel["assemblyInfo"]["atypical"] = {"isAtypical": True, "warnings": ["low contig N50"]}
    assert report_row(camel, "Chlorophyta")["atypical_reasons"] == "low contig N50"
    assert report_row(report("GCA_22.1", "Chlorella vulgaris"), "Chlorophyta")["atypical_reasons"] == ""


def test_names_without_a_species_are_not_merged():
    assert no_species_name("Trebouxia sp.")
    assert no_species_name("uncultured Bathycoccus")
    assert no_species_name("Trebouxiophyceae sp.")
    assert no_species_name("Symbiodiniaceae")
    assert not no_species_name("Chlorella sp. NC64A")
    assert not no_species_name("Bathycoccus prasinos")
    rows = [report_row(r, "Chlorophyta") for r in [
        report("GCA_11.1", "Trebouxia sp.", n50=100),
        report("GCA_12.1", "Trebouxia sp.", n50=200),
        report("GCA_13.1", "uncultured Bathycoccus"),
        report("GCA_14.1", "uncultured Bathycoccus"),
        report("GCA_15.1", "Bathycoccus prasinos", n50=100),
        report("GCA_16.1", "Bathycoccus prasinos", n50=200),
        report("GCA_17.1", "Chlorella sp.", strain="A1"),
        report("GCA_18.1", "Chlorella sp.", strain="A1", n50=50),
    ]]
    ids = {r["id"] for r in choose(rows)}
    # every bare-genus assembly is kept; a named species or a named strain still gets one
    assert ids == {"GCA_11.1", "GCA_12.1", "GCA_13.1", "GCA_14.1", "GCA_16.1", "GCA_17.1"}
    why = {r["id"]: r["chosen"] for r in rows}
    assert why["GCA_11.1"] == "yes: no species name"
    assert why["GCA_15.1"].startswith("no: another assembly")
