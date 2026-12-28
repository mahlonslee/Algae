import random

from genome_ani.catalog import CATALOG_COLUMNS, ncbi_flags, report_row
from genome_ani.cli import main
from genome_ani.db import misnamed, read_tsv, right_name, write_tsv

from conftest import fragment, mutate, rand_seq, report, write_fasta

ACC, WRONG, RIGHT = "GCA_019702425.1", "Pelagococcus subviridis", "Micromonas pusilla"


def test_list_and_lookup():
    for e in misnamed().values():
        assert all(e[c] for c in ("accession", "ncbi_organism", "organism", "taxid", "group", "evidence"))
    assert right_name(ACC, WRONG)["organism"] == RIGHT
    assert right_name("GCA_019702425.2", WRONG)                      # a later version, same wrong name
    assert right_name("GCA_019702425.2", "Micromonas pusilla") is None   # NCBI has renamed it
    assert right_name("GCA_1.1", WRONG) is None                      # a real one keeps its name


def test_new_catalog_uses_the_right_name():
    r = report_row(report(ACC, WRONG), "Ochrophyta")
    assert (r["organism"], r["group"], r["species_key"], r["taxid"]) == (RIGHT, "Chlorophyta", RIGHT, "38833")


def test_old_database_gives_the_right_name(tmp_path):
    """Sketch, index and catalog made before the fix, all with NCBI's wrong name."""
    rng = random.Random(5)
    g = rand_seq(rng, 300_000)
    db, out = tmp_path / "db", tmp_path / "out"
    write_fasta(tmp_path / "ref.fa", [g])
    write_fasta(tmp_path / "bin.fa", fragment(rng, mutate(rng, g, 0.005)))
    (tmp_path / "t.tsv").write_text(f"path\tid\torganism\tgroup\nref.fa\t{ACC}\t{WRONG}\tOchrophyta\n")
    assert main(["add", "--db", str(db), "--fasta", str(tmp_path / "ref.fa"), "--table", str(tmp_path / "t.tsv")]) == 0
    row = {**report_row(report("GCA_1.1", WRONG), "Ochrophyta"), "id": ACC, "atypical": "yes", "chosen": "yes",
           "atypical_reasons": "unverified source organism"}
    for f in ("catalog.tsv", "catalog_all.tsv"):
        write_tsv(db / f, CATALOG_COLUMNS, [row])

    def check():
        assert main(["search", "--db", str(db), "--bins", str(tmp_path / "bin.fa"), "--out", str(out)]) == 0
        (r,) = read_tsv(out / "ani.tsv")
        assert (r["call"], r["best_ref"], r["best_organism"], r["best_group"]) == ("known_species", ACC, RIGHT, "Chlorophyta")
        assert r["best_ref_ncbi_flag"] == f"misnamed at NCBI as {WRONG}; unverified source organism"
    check()

    # extend writes the right name into both catalog files, also when it adds nothing
    (tmp_path / "l.tsv").write_text(f"accession\n{ACC}\n")
    assert main(["extend", "--db", str(db), "--accessions", str(tmp_path / "l.tsv")]) == 0
    for f in ("catalog.tsv", "catalog_all.tsv"):
        (r,) = read_tsv(db / f)
        assert (r["organism"], r["group"], r["species_key"], r["chosen"]) == (RIGHT, "Chlorophyta", RIGHT, "yes")
    assert ncbi_flags(db)[ACC].startswith("misnamed")
    check()
