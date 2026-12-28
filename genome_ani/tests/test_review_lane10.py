"""Lane 10 review fixes (2026-12-22)."""

import random

from genome_ani.db import Database, build_index, sketch_dir
from genome_ani.kmers import sketch_fasta
from genome_ani.search import compare, sketch_bin

from conftest import fragment, mutate, rand_seq, write_fasta


def test_two_species_flag_looks_past_a_second_assembly_of_the_best_species(tmp_path):
    """Best X at 99.5, another assembly of X at 99, Y at 97: Y must raise the flag even though
    the runner-up has the same name as the best."""
    rng = random.Random(21)
    a = rand_seq(rng, 300_000)
    refs = {"x1": (a, "Chlorella testensis"),
            "x2": (mutate(rng, a, 0.004), "Chlorella testensis"),
            "y1": (mutate(rng, a, 0.025), "Chlorella otheria")}
    db = tmp_path / "db"
    sketch_dir(db).mkdir(parents=True)
    for gid, (seq, org) in refs.items():
        f = write_fasta(tmp_path / f"{gid}.fa", fragment(rng, seq, 50_000, 100_000))
        sketch_fasta(f, gid, meta={"organism": org}).write(sketch_dir(db) / f"{gid}.gsk")
    build_index(db)
    q = write_fasta(tmp_path / "bin.fa", fragment(rng, mutate(rng, a, 0.002)))
    with Database(db) as d:
        res = compare(sketch_bin(q, d.k, d.scaled), d)
        names = [h.ref.id for h in res.hits]
    assert res.call == "known_species" and names[:2] in (["x1", "x2"], ["x2", "x1"]), names
    assert res.hits[2].ref.id == "y1" and res.hits[2].ani >= 95
    assert "two_species_at_95" in res.flags


def test_a_download_cut_short_is_tried_again(fake_ncbi, tmp_path, monkeypatch):
    """A transfer that ends early leaves half a zip. It used to count as a permanent failure
    for the rest of the run; it is now retried like a network error."""
    from genome_ani import catalog
    monkeypatch.setattr(catalog.time, "sleep", lambda s: None)
    rng = random.Random(5)
    fake_ncbi.genomes = {"GCA_40.1": [rand_seq(rng, 30_000)]}
    fake_ncbi.truncate = {"GCA_40.1": 1}
    dest = catalog.download_genome("GCA_40.1", tmp_path / "GCA_40.1.zip", api=fake_ncbi.url)
    import zipfile
    assert zipfile.is_zipfile(dest)
    assert sum("/download" in c for c in fake_ncbi.calls) == 2


def test_a_zip_without_genome_is_still_not_retried(fake_ncbi, tmp_path, monkeypatch):
    from genome_ani import catalog
    import pytest
    monkeypatch.setattr(catalog.time, "sleep", lambda s: None)
    monkeypatch.setattr(catalog, "is_fasta_name", lambda n: False)
    rng = random.Random(5)
    fake_ncbi.genomes = {"GCA_41.1": [rand_seq(rng, 30_000)]}
    with pytest.raises(catalog.FetchError, match="no genome FASTA"):
        catalog.download_genome("GCA_41.1", tmp_path / "GCA_41.1.zip", api=fake_ncbi.url)
    assert sum("/download" in c for c in fake_ncbi.calls) == 1


def test_fetch_downloads_to_a_scratch_folder(fake_ncbi, tmp_path):
    """--download-dir: zips land in scratch (the PC's X: drive), not beside the database,
    and are deleted once sketched."""
    from genome_ani.catalog import build_catalog
    from genome_ani.cli import main
    from conftest import report
    rng = random.Random(8)
    fake_ncbi.genomes = {"GCA_50.1": [rand_seq(rng, 40_000)]}
    fake_ncbi.reports = {"Rhodophyta": [report("GCA_50.1", "Porphyra scratchii")]}
    db, scratch = tmp_path / "db", tmp_path / "scratch"
    build_catalog(db, ["Rhodophyta"], api=fake_ncbi.url)
    assert main(["fetch", "--db", str(db), "--api", fake_ncbi.url, "--download-dir", str(scratch)]) == 0
    assert (sketch_dir(db) / "GCA_50.1.gsk").exists()
    assert scratch.is_dir() and not list(scratch.iterdir())
    assert not (db / "downloads").exists()
