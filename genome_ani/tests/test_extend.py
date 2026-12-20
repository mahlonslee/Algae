import json
import random

import pytest

from genome_ani.catalog import (CATALOG_COLUMNS, CYANIDIALES_REPS, build_catalog, extend_catalog,
                                read_accession_list, report_row)
from genome_ani.cli import main
from genome_ani.db import Database, read_tsv, sketch_dir, write_tsv

from conftest import rand_seq, report


def _row(acc, organism, chosen="yes", group="Rhodophyta", **kw):
    r = report_row(report(acc, organism, **kw), group)
    r["chosen"] = chosen
    return r


def _db(tmp_path, chosen, others=(), with_all=True):
    db = tmp_path / "db"
    db.mkdir()
    write_tsv(db / "catalog.tsv", CATALOG_COLUMNS, chosen)
    if with_all:
        write_tsv(db / "catalog_all.tsv", CATALOG_COLUMNS, list(chosen) + list(others))
    return db


def _list(tmp_path, lines, name="reps.tsv"):
    p = tmp_path / name
    p.write_text("# a comment\r\naccession\torganism\tncbi_organism\tani_group\tnote\r\n"
                 + "".join(ln + "\r\n" for ln in lines), encoding="utf-8", newline="")
    return p


def test_packaged_list():
    rows = read_accession_list(CYANIDIALES_REPS)
    assert len(rows) == 10 and len({r["accession"] for r in rows}) == 10
    assert all(r["accession"].startswith("GCA_") and r["organism"] and r["ncbi_organism"] for r in rows)
    assert sorted(int(r["ani_group"]) for r in rows) == list(range(1, 11))
    assert sum(r["ncbi_organism"] == "Galdieria sulphuraria" for r in rows) == 3
    assert b"\n#" in CYANIDIALES_REPS.read_bytes()[:400]      # comment lines are skipped


def test_already_present_exact_version_and_twin(fake_ncbi, tmp_path, capsys):
    db = _db(tmp_path, [_row("GCA_100.1", "Galdieria sulphuraria"),
                        _row("GCA_200.2", "Cyanidium caldarium"),
                        _row("GCF_300.1", "Cyanidioschyzon merolae strain 10D")],
             others=[_row("GCA_300.1", "Cyanidioschyzon merolae strain 10D", chosen="no: RefSeq copy listed")])
    before = (db / "catalog.tsv").read_bytes()
    lst = _list(tmp_path, ["GCA_100.1\tGaldieria sulphuraria 074W\tGaldieria sulphuraria\t8\t",
                           "GCA_200.1\tCyanidium caldarium NIES-551\tCyanidium caldarium\t3",
                           "GCA_300.1\tCyanidioschyzon merolae 10D\tCyanidioschyzon merolae\t2\tRefSeq twin"])
    assert main(["extend", "--db", str(db), "--accessions", str(lst), "--api", fake_ncbi.url]) == 0
    out = capsys.readouterr().out
    assert "GCA_100.1: already in the catalog as GCA_100.1 Galdieria sulphuraria" in out
    assert "GCA_200.1: already in the catalog as GCA_200.2 Cyanidium caldarium" in out
    assert "GCA_300.1: already in the catalog as GCF_300.1 Cyanidioschyzon merolae strain 10D" in out
    assert "3 listed, 3 already in the catalog, 0 added" in out
    # nothing renamed, nothing written, NCBI not asked
    assert (db / "catalog.tsv").read_bytes() == before
    assert fake_ncbi.calls == []


def test_added_from_catalog_all_without_ncbi(fake_ncbi, tmp_path, capsys):
    db = _db(tmp_path, [_row("GCA_100.1", "Galdieria sulphuraria", bp=14_000_000),
                        _row("GCA_050.1", "Chlorella vulgaris", group="Chlorophyta")],
             others=[_row("GCA_101.1", "Galdieria sulphuraria", chosen="no: another assembly of Galdieria sulphuraria",
                          bp=12_000_000),
                     _row("GCA_102.1", "Galdieria sulphuraria", chosen="no: another assembly of Galdieria sulphuraria")])
    (db / "catalog.json").write_text(json.dumps({"assemblies": 4, "chosen": 2, "taxa": ["Rhodophyta"]}))
    lst = _list(tmp_path, ["GCA_100.1\tGaldieria sulphuraria 074W\tGaldieria sulphuraria\t8\t",
                           "GCA_101.1\tGaldieria sulphuraria 5572 (own 95% ANI lineage)\tGaldieria sulphuraria\t9\t"])
    assert main(["extend", "--db", str(db), "--accessions", str(lst), "--api", fake_ncbi.url]) == 0
    out = capsys.readouterr().out
    assert "2 listed, 1 already in the catalog, 1 added (0.012 Gb to fetch), 0 unknown" in out
    assert "genome_ani fetch" in out
    assert fake_ncbi.calls == []
    rows = read_tsv(db / "catalog.tsv")
    assert list(rows[0]) == CATALOG_COLUMNS
    # sorted by group, organism, id as the catalog command does
    assert [r["id"] for r in rows] == ["GCA_050.1", "GCA_100.1", "GCA_101.1"]
    new = rows[2]
    assert new["organism"] == "Galdieria sulphuraria 5572 (own 95% ANI lineage)"
    assert new["chosen"] == "yes: extend (95% ANI group 9)" and new["bp"] == "12000000"
    assert new["group"] == "Rhodophyta" and new["species_key"] == "Galdieria sulphuraria"
    # the existing row keeps its name
    assert rows[1]["organism"] == "Galdieria sulphuraria" and rows[1]["chosen"] == "yes"
    allrows = {r["id"]: r for r in read_tsv(db / "catalog_all.tsv")}
    assert allrows["GCA_101.1"]["chosen"] == "yes: extend (95% ANI group 9)"
    assert allrows["GCA_101.1"]["organism"] == new["organism"]
    assert allrows["GCA_102.1"]["chosen"].startswith("no:") and len(allrows) == 4
    js = json.loads((db / "catalog.json").read_text())
    assert js["chosen"] == 3 and js["extended"] == ["GCA_101.1"] and js["taxa"] == ["Rhodophyta"]
    assert js["groups"]["Rhodophyta"] == {"genomes": 2, "gb": 0.03}
    # again: nothing to add, nothing rewritten
    before = (db / "catalog.tsv").read_bytes()
    assert main(["extend", "--db", str(db), "--accessions", str(lst), "--api", fake_ncbi.url]) == 0
    assert "2 listed, 2 already in the catalog, 0 added" in capsys.readouterr().out
    assert (db / "catalog.tsv").read_bytes() == before and fake_ncbi.calls == []


def test_one_ncbi_request_for_the_rest_and_unknown(fake_ncbi, tmp_path, capsys):
    db = _db(tmp_path, [_row("GCA_100.1", "Galdieria sulphuraria")],
             others=[_row("GCA_101.1", "Galdieria sulphuraria", chosen="no: another assembly of Galdieria sulphuraria")])
    fake_ncbi.assemblies = [report("GCA_400.1", "Galdieria partita", bp=500_000),
                            report("GCA_500.2", "Galdieria sp.", camel=True),
                            report("GCA_600.1", "Not asked for")]
    lst = _list(tmp_path, ["GCA_101.1\tGaldieria sulphuraria 5572\tGaldieria sulphuraria\t9\t",
                           "GCA_400.1\tGaldieria partita NBRC 102759\tGaldieria partita\t6\tnote",
                           "GCA_500.2\tGaldieria mesoamericana ACUF 138\tGaldieria mesoamericana\t5\t",
                           "GCA_999.1\tNo such alga\tNo such alga\t11\t",
                           "GCF_400.1\tthe RefSeq copy of one listed above\t\t6\t"])
    r = extend_catalog(db, [lst], api=fake_ncbi.url)
    assert len(fake_ncbi.calls) == 1
    call = fake_ncbi.calls[0]
    assert "/genome/accession/" in call and "/dataset_report" in call
    assert all(a in call for a in ("GCA_400.1", "GCA_500.2", "GCA_999.1")) and "GCA_101.1" not in call
    assert [x["id"] for x in r["added"]] == ["GCA_101.1", "GCA_400.1", "GCA_500.2"]
    assert r["unknown"] == ["GCA_999.1"] and r["listed"] == 5
    assert [(e["accession"], row["id"]) for e, row in r["present"]] == [("GCF_400.1", "GCA_400.1")]
    rows = {x["id"]: x for x in read_tsv(db / "catalog.tsv")}
    assert set(rows) == {"GCA_100.1", "GCA_101.1", "GCA_400.1", "GCA_500.2"}
    assert rows["GCA_400.1"]["organism"] == "Galdieria partita NBRC 102759" and rows["GCA_400.1"]["bp"] == "500000"
    assert rows["GCA_400.1"]["group"] == "Rhodophyta" and rows["GCA_400.1"]["source"] == "NCBI GenBank"
    assert rows["GCA_500.2"]["chosen"] == "yes: extend (95% ANI group 5)"
    # the two files agree
    allrows = {x["id"]: x for x in read_tsv(db / "catalog_all.tsv")}
    assert all(allrows[i] == rows[i] for i in rows)
    # again: the three are there now; only the unknown one is asked for
    r = extend_catalog(db, [lst], api=fake_ncbi.url)
    assert not r["added"] and r["unknown"] == ["GCA_999.1"] and len(r["present"]) == 4
    assert len(fake_ncbi.calls) == 2 and "GCA_400.1" not in fake_ncbi.calls[1]
    assert main(["extend", "--db", str(db), "--accessions", str(lst), "--api", fake_ncbi.url]) == 0
    out = capsys.readouterr().out
    assert "GCA_999.1: not known to NCBI" in out and "5 listed, 4 already in the catalog, 0 added (0.0 Gb" in out \
        and "1 unknown" in out


def test_extend_usage_errors(fake_ncbi, tmp_path, capsys):
    assert main(["extend", "--db", str(tmp_path / "nothing"), "--api", fake_ncbi.url]) == 2
    assert "run the catalog command first" in capsys.readouterr().err
    db = _db(tmp_path, [_row("GCA_100.1", "Galdieria sulphuraria")], with_all=False)
    assert main(["extend", "--db", str(db), "--accessions", str(tmp_path / "no.tsv"), "--api", fake_ncbi.url]) == 2
    bad = tmp_path / "bad.tsv"
    bad.write_text("id\tname\nGCA_1.1\tx\n")
    assert main(["extend", "--db", str(db), "--accessions", str(bad), "--api", fake_ncbi.url]) == 2
    assert "no 'accession' column" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        main(["extend"])
    assert fake_ncbi.calls == []


def test_default_list_without_catalog_all(fake_ncbi, tmp_path, capsys):
    """The packaged list against a catalog that has the two RefSeq genomes: eight are asked for at once."""
    db = _db(tmp_path, [_row("GCF_000091205.1", "Cyanidioschyzon merolae strain 10D"),
                        _row("GCF_000341285.1", "Galdieria sulphuraria")], with_all=False)
    listed = read_accession_list(CYANIDIALES_REPS)
    fake_ncbi.assemblies = [report(e["accession"], e["ncbi_organism"]) for e in listed]
    assert main(["extend", "--db", str(db), "--api", fake_ncbi.url]) == 0
    assert "10 listed, 2 already in the catalog, 8 added" in capsys.readouterr().out
    assert len(fake_ncbi.calls) == 1 and fake_ncbi.calls[0].count("GCA_") == 8
    rows = read_tsv(db / "catalog.tsv")
    assert len(rows) == 10
    assert sum(r["organism"].startswith("Galdieria sulphuraria") for r in rows) == 3
    assert not (db / "catalog_all.tsv").exists()
    assert main(["extend", "--db", str(db), "--api", fake_ncbi.url]) == 0
    assert "10 already in the catalog, 0 added" in capsys.readouterr().out and len(fake_ncbi.calls) == 1


def test_catalog_extend_then_fetch_only_the_added(fake_ncbi, tmp_path, capsys):
    rng = random.Random(8)
    fake_ncbi.genomes = {a: [rand_seq(rng, 40_000)] for a in ("GCA_700.1", "GCA_701.1", "GCA_702.1", "GCA_703.1")}
    fake_ncbi.reports = {"Rhodophyta": [report("GCA_700.1", "Galdieria sulphuraria", level="Chromosome"),
                                        report("GCA_701.1", "Galdieria sulphuraria"),
                                        report("GCA_703.1", "Galdieria sulphuraria", level="Contig")]}
    fake_ncbi.assemblies = [report("GCA_702.1", "Cyanidium caldarium")]
    db = tmp_path / "db"
    assert main(["catalog", "--db", str(db), "--taxon", "Rhodophyta", "--api", fake_ncbi.url]) == 0
    assert main(["fetch", "--db", str(db), "--api", fake_ncbi.url, "--threads", "2"]) == 0
    assert [p.name for p in sketch_dir(db).glob("*.gsk")] == ["GCA_700.1.gsk"]
    lst = _list(tmp_path, ["GCA_700.1\tGaldieria sulphuraria 074W\tGaldieria sulphuraria\t8\t",
                           "GCA_701.1\tGaldieria sulphuraria 5572 (own 95% ANI lineage)\tGaldieria sulphuraria\t9\t",
                           "GCA_702.1\tGaldieria yellowstonensis 108.79 E11\tGaldieria yellowstonensis\t4\t"])
    n = len(fake_ncbi.calls)
    assert main(["extend", "--db", str(db), "--accessions", str(lst), "--api", fake_ncbi.url]) == 0
    assert len(fake_ncbi.calls) == n + 1 and "GCA_702.1" in fake_ncbi.calls[n] and "GCA_701.1" not in fake_ncbi.calls[n]
    n = len(fake_ncbi.calls)
    assert main(["fetch", "--db", str(db), "--api", fake_ncbi.url, "--threads", "2"]) == 0
    assert sorted(c.split("/accession/")[1].split("/")[0] for c in fake_ncbi.calls[n:]) == ["GCA_701.1", "GCA_702.1"]
    with Database(db) as d:
        g = {x.id: x for x in d.genomes}
    assert set(g) == {"GCA_700.1", "GCA_701.1", "GCA_702.1"}
    assert g["GCA_700.1"].organism == "Galdieria sulphuraria"          # sketched before: keeps its name
    assert g["GCA_701.1"].organism == "Galdieria sulphuraria 5572 (own 95% ANI lineage)"
    assert g["GCA_702.1"].organism == "Galdieria yellowstonensis 108.79 E11" and g["GCA_702.1"].group == "Rhodophyta"
    # catalog --extend does both steps; the sketches made before are kept
    capsys.readouterr()
    assert main(["catalog", "--db", str(db), "--taxon", "Rhodophyta", "--api", fake_ncbi.url,
                 "--extend", str(lst)]) == 0
    assert "3 listed, 1 already in the catalog, 2 added" in capsys.readouterr().out
    assert [r["id"] for r in read_tsv(db / "catalog.tsv")] == ["GCA_700.1", "GCA_701.1", "GCA_702.1"]
    n = len(fake_ncbi.calls)
    assert main(["fetch", "--db", str(db), "--api", fake_ncbi.url]) == 0
    assert fake_ncbi.calls[n:] == []
    assert build_catalog(db, ["Rhodophyta"], api=fake_ncbi.url)["chosen"] == 1
