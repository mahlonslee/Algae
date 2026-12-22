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
