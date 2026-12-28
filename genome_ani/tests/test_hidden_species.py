import random

from genome_ani.catalog import (CATALOG_COLUMNS, CYANIDIALES_REPS, NAMED_SPECIES_REPS, genus_left_out, genus_of,
                                read_accession_list, report_row)
from genome_ani.cli import main
from genome_ani.db import read_tsv, write_tsv

from conftest import fragment, mutate, rand_seq, report, write_fasta


def _row(acc, organism, chosen="yes"):
    r = report_row(report(acc, organism), "Chlorophyta")
    r["chosen"] = chosen
    return r


def test_genus_of():
    assert genus_of("Micromonas commoda RCC299") == "Micromonas"
    assert genus_of("uncultured Micromonas") == "Micromonas"
    assert genus_of("[Chlorella] sp. A99") == "Chlorella"
    assert genus_of("uncultured") == "" and genus_of("") == ""


def test_genus_left_out(tmp_path):
    assert genus_left_out(tmp_path) == {}
    write_tsv(tmp_path / "catalog_all.tsv", CATALOG_COLUMNS, [
        _row("GCF_1.1", "Micromonas commoda"),
        _row("GCA_1.1", "Micromonas commoda", "no: RefSeq copy listed"),
        _row("GCA_2.1", "Micromonas commoda", "no: another assembly of Micromonas commoda"),
        _row("GCA_3.1", "Micromonas pusilla", "no: larger than 1 Gb"),
        _row("GCA_4.1", "Ostreococcus tauri", "yes: extend")])
    assert genus_left_out(tmp_path) == {"Micromonas": 2}


def test_named_species_list():
    rows = read_accession_list(NAMED_SPECIES_REPS)
    acc = [r["accession"] for r in rows]
    assert len(set(acc)) == len(acc) == 39 and "GCA_977109175.1" in acc
    assert all(r["organism"] and r["ani_group"] and r["group"] for r in rows)
    assert not set(acc) & {r["accession"] for r in read_accession_list(CYANIDIALES_REPS)}


def test_hidden_species_is_flagged_then_found(fake_ncbi, tmp_path):
    """Two species under one name. The catalog keeps one, so a bin of the other reads as new: the
    call is flagged. Once the left-out assembly is added, the bin is known and the flag is gone."""
    rng = random.Random(11)
    kept = rand_seq(rng, 300_000)
    hidden = mutate(rng, kept, 0.09)
    fake_ncbi.genomes = {"GCA_20.1": [kept], "GCA_21.1": [hidden]}
    fake_ncbi.reports = {"Chlorophyta": [report("GCA_20.1", "Micromonas testensis", level="Chromosome"),
                                         report("GCA_21.1", "Micromonas testensis", level="Contig")]}
    db, out = tmp_path / "db", tmp_path / "out"
    write_fasta(tmp_path / "hidden_bin.fa", fragment(rng, mutate(rng, hidden, 0.01)))
    write_fasta(tmp_path / "kept_bin.fa", fragment(rng, mutate(rng, kept, 0.01)))
    bins = [str(tmp_path / "hidden_bin.fa"), str(tmp_path / "kept_bin.fa")]

    def run():
        assert main(["fetch", "--db", str(db), "--api", fake_ncbi.url]) == 0
        assert main(["search", "--db", str(db), "--bins", *bins, "--out", str(out)]) == 0
        return {r["bin"]: r for r in read_tsv(out / "ani.tsv")}

    assert main(["catalog", "--db", str(db), "--taxon", "Chlorophyta", "--api", fake_ncbi.url]) == 0
    r = run()
    assert r["hidden_bin"]["call"] != "known_species"
    assert "unchecked_assemblies_in_genus" in r["hidden_bin"]["flags"].split(",")
    assert r["hidden_bin"]["genus_not_compared"] == "Micromonas:1"
    assert r["kept_bin"]["call"] == "known_species" and r["kept_bin"]["genus_not_compared"] == ""
    assert "unchecked" not in r["kept_bin"]["flags"]

    lst = tmp_path / "add.tsv"
    lst.write_text("accession\torganism\tani_group\tgroup\nGCA_21.1\tMicromonas testensis B\tm-2\tChlorophyta\n")
    assert main(["extend", "--db", str(db), "--accessions", str(lst), "--api", fake_ncbi.url]) == 0
    r = run()
    assert r["hidden_bin"]["call"] == "known_species" and r["hidden_bin"]["best_ref"] == "GCA_21.1"
    assert r["hidden_bin"]["genus_not_compared"] == "" and "unchecked" not in r["hidden_bin"]["flags"]


def test_extend_takes_the_named_list_and_its_groups(fake_ncbi, tmp_path):
    write_tsv(tmp_path / "catalog.tsv", CATALOG_COLUMNS, [_row("GCA_1.1", "Micromonas commoda")])
    listed = read_accession_list(NAMED_SPECIES_REPS)
    fake_ncbi.assemblies = [report(e["accession"], e["ncbi_organism"]) for e in listed]
    assert main(["extend", "--db", str(tmp_path), "--accessions", "named-species", "--api", fake_ncbi.url]) == 0
    rows = {r["id"]: r for r in read_tsv(tmp_path / "catalog.tsv")}
    assert len(rows) == 40 and rows["GCA_977109175.1"]["group"] == "Chlorophyta"
    assert rows["GCA_036940085.2"]["group"] == "Bacillariophyta"
