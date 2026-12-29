import json
import random

import pytest

from genome_ani.cli import main
from genome_ani.db import Database, build_index, read_tsv, sketch_dir
from genome_ani.kmers import Sketch, read_fasta, sketch_fasta, thin
from genome_ani.search import compare, search, sketch_bin, window_bounds

from conftest import fragment, mutate, ncbi_zip, rand_seq, write_fasta


@pytest.fixture(scope="module")
def db(genomes, tmp_path_factory):
    d = tmp_path_factory.mktemp("db")
    sketch_dir(d).mkdir()
    for name, org in (("refA", "Chlorella testensis"), ("refB", "Nannochloropsis fakea")):
        sketch_fasta(genomes[name], name, meta={"organism": org, "group": "Chlorophyta"}).write(
            sketch_dir(d) / f"{name}.gsk")
    build_index(d)
    return d


def results_by_bin(db, genomes, **kw):
    res = search(db, sorted(genomes["bins"].glob("*.fa")), **kw)
    with Database(db) as d:
        names = {g.gid: g.id for g in d.genomes}
    return {r.name: (r, names.get(r.best.gid) if r.best else None) for r in res}


def test_sketch_round_trip_and_formats(genomes, tmp_path):
    sk = sketch_fasta(genomes["refA"], "refA", meta={"organism": "x"})
    sk.write(tmp_path / "a.gsk")
    back = Sketch.read(tmp_path / "a.gsk")
    assert back.values == sk.values and back.meta["organism"] == "x" and back.meta["bp"] == 600_000
    assert list(back.values) == sorted(set(back.values))
    # the same genome in an NCBI zip, gzipped, lower case: the same sketch
    seqs = [s.decode() for _, s in read_fasta(genomes["refA"])]
    (tmp_path / "a.zip").write_bytes(ncbi_zip("GCA_1", [s.lower() for s in seqs]))
    assert sketch_fasta(tmp_path / "a.zip", "z").values == sk.values
    import gzip
    with gzip.open(tmp_path / "a.fa.gz", "wt") as fh:
        fh.write("".join(f">s{i}\n{s}\n" for i, s in enumerate(seqs)))
    assert sketch_fasta(tmp_path / "a.fa.gz", "g").values == sk.values
    # the zip is closed afterwards (Windows could not delete it otherwise)
    (tmp_path / "a.zip").unlink()
    with pytest.raises(ValueError):
        Sketch.read(genomes["refA"])
    data = (tmp_path / "a.gsk").read_bytes()
    (tmp_path / "t.gsk").write_bytes(data[:-16])
    with pytest.raises(ValueError, match="truncated"):
        Sketch.read(tmp_path / "t.gsk")


def test_windows():
    assert window_bounds(5000, 10000) == [(0, 5000)]
    assert window_bounds(15000, 10000) == [(0, 15000)]
    w = window_bounds(100_001, 10000)
    assert w[0][0] == 0 and w[-1][1] == 100_001 and len(w) == 10
    assert all(b[0] == a[1] for a, b in zip(w, w[1:]))


def test_ani_tracks_divergence(db, genomes):
    r = results_by_bin(db, genomes)
    for pct in (1, 3, 5, 8):
        res, ref = r[f"div{pct}"]
        assert ref == "refA"
        assert abs(res.best.ani - (100 - pct)) < 0.6, (pct, res.best.ani)
        assert res.best.af_query > 95
    assert r["div1"][0].call == r["div3"][0].call == "known_species"
    assert r["div8"][0].call == "new_species"
    # 5% divergence sits on the cut-off: whichever side, it is flagged
    assert "ani_near_cutoff" in r["div5"][0].flags


def test_partial_and_unrelated(db, genomes):
    r = results_by_bin(db, genomes)
    res, ref = r["part40"]
    assert ref == "refA" and res.call == "known_species"
    assert abs(res.best.af_query - 40) < 4 and res.best.ani > 98.4
    assert abs(res.best.af_ref - 40) < 4
    res, ref = r["part10"]
    assert res.call == "no_close_genome" and "partial_match_at_species_level" in res.flags
    assert res.best.af_query < 15
    res, ref = r["unrelated"]
    assert res.call == "no_close_genome" and ref is None and not res.hits
    assert r["tiny"][0].call == "not_assessed"


def test_thresholds_change_calls(db, genomes):
    r = results_by_bin(db, genomes, min_ani=97.5, min_af=50)
    assert r["div1"][0].call == "known_species"
    assert r["div3"][0].call == "new_species"
    assert r["part40"][0].call == "no_close_genome"


def test_parallel_equals_serial(db, genomes):
    a = results_by_bin(db, genomes)
    b = results_by_bin(db, genomes, threads=3)
    assert {k: (v[0].call, v[0].best.ani if v[0].best else None) for k, v in a.items()} == \
           {k: (v[0].call, v[0].best.ani if v[0].best else None) for k, v in b.items()}


def test_index_many_genomes(tmp_path):
    """Genome numbers in the index belong to the right genomes, and k-mers shared by
    several genomes list all of them."""
    rng = random.Random(3)
    sketch_dir(tmp_path).mkdir()
    base = rand_seq(rng, 200_000)
    seqs = {}
    for i in range(12):
        s = mutate(rng, base, 0.02) if i % 3 == 0 else rand_seq(rng, 150_000)
        seqs[f"g{i:02d}"] = s
        p = write_fasta(tmp_path / f"g{i:02d}.fa", [s])
        sketch_fasta(p, f"g{i:02d}", meta={"organism": f"Genus sp{i}"}).write(sketch_dir(tmp_path) / f"g{i:02d}.gsk")
    meta = build_index(tmp_path, index_scaled=400)
    with Database(tmp_path) as d:
        assert len(d) == 12 and meta["values"] == len(d._v.view)
        v = list(d._v.view)
        assert v == sorted(v)
        for g in d.genomes:
            own = set(thin(Sketch.read(sketch_dir(tmp_path) / g.sketch).values, 400))
            assert all(g.gid in d.lookup(x) for x in list(own)[:50])
        q = write_fasta(tmp_path / "q.fa", fragment(rng, mutate(rng, base, 0.01)))
        b = sketch_bin(q, d.k, d.scaled)
        res = compare(b, d)
        hit_ids = {d.genomes[h.gid].id for h in res.hits}
        assert hit_ids == {"g00", "g03", "g06", "g09"}
        assert res.call == "known_species" and "two_species_at_95" in res.flags


def test_index_refuses_mixed_k_and_duplicates(tmp_path, genomes):
    sketch_dir(tmp_path).mkdir()
    sketch_fasta(genomes["refA"], "x", k=21).write(sketch_dir(tmp_path) / "a.gsk")
    sketch_fasta(genomes["refB"], "y", k=19).write(sketch_dir(tmp_path) / "b.gsk")
    with pytest.raises(ValueError, match="k=19"):
        build_index(tmp_path)
    sketch_fasta(genomes["refB"], "x", k=21).write(sketch_dir(tmp_path) / "b.gsk")
    with pytest.raises(ValueError, match="same genome id"):
        build_index(tmp_path)
    with pytest.raises(ValueError, match="no index"):
        Database(tmp_path)


def test_rebuild_while_open_and_mixed_scale(db, genomes, tmp_path):
    """A search holding the old index keeps working while the index is rebuilt (fetch adds
    genomes during a pilot), and names come from the genome compared, not a later index."""
    import shutil
    d = tmp_path / "db"
    shutil.copytree(db, d)
    b = sketch_bin(genomes["bins"] / "div1.fa", 21, 200)
    with Database(d) as old:
        # a new genome sorting first shifts every genome number
        sketch_fasta(genomes["refB"], "aaa_first", meta={"organism": "Aaa first"}).write(sketch_dir(d) / "aaa.gsk")
        build_index(d)
        res = compare(b, old)
        assert res.best.ref.id == "refA" and res.call == "known_species"
    with Database(d) as new:
        assert len(new) == 3 and compare(b, new).best.ref.id == "refA"
    build_index(d)                                   # Windows: the old files go once nothing maps them
    assert len(list(d.glob("index-*.u64"))) == 1
    sketch_fasta(genomes["refB"], "coarse", scaled=1000).write(sketch_dir(d) / "coarse.gsk")
    with pytest.raises(ValueError, match="same scale"):
        build_index(d)


def test_index_stale_files_refused(db, tmp_path):
    import shutil
    d = tmp_path / "db"
    shutil.copytree(db, d)
    files = json.loads((d / "index.json").read_text())["files"]
    with open(d / files["ids"], "ab") as fh:
        fh.write(b"\0\0\0\0")
    with pytest.raises(ValueError, match="rebuild"):
        Database(d)


def test_cli_search(db, genomes, tmp_path, capsys):
    out = tmp_path / "out"
    assert main(["search", "--db", str(db), "--bins", str(genomes["bins"]), "--out", str(out),
                 "--threads", "2"]) == 0
    rows = {r["bin"]: r for r in read_tsv(out / "ani.tsv")}
    assert rows["div1"]["call"] == "known_species" and rows["div1"]["best_ref"] == "refA"
    assert rows["div1"]["best_organism"] == "Chlorella testensis"
    assert rows["unrelated"]["call"] == "no_close_genome" and rows["unrelated"]["ani"] == ""
    hits = read_tsv(out / "ani_hits.tsv")
    assert any(h["bin"] == "part40" and h["ref"] == "refA" for h in hits)
    params = json.loads((out / "params.json").read_text())
    assert params["min_ani"] == 95.0 and params["db_genomes"] == 2 and params["min_assessed_pct"] == 50.0
    assert float(rows["div1"]["assessed_pct"]) > 99
    assert main(["info", "--db", str(db)]) == 0
    assert "Chlorophyta: 2 genomes" in capsys.readouterr().out
    assert main(["search", "--db", str(tmp_path / "nothing"), "--bins", str(genomes["bins"]),
                 "--out", str(out)]) == 2


def test_uneven_divergence(db, genomes, tmp_path):
    """Conserved and fast regions alternating (1% and 9%, true mean 5%): per-window averaging
    keeps the estimate near the truth (pooling containment read 96.6 here), and it is flagged."""
    rng = random.Random(9)
    a = genomes["A"]
    q = "".join(mutate(rng, a[i:i + 20_000], 0.01 if (i // 20_000) % 2 == 0 else 0.09)
                for i in range(0, len(a), 20_000))
    p = write_fasta(tmp_path / "blocks.fa", fragment(rng, q))
    with Database(db) as d:
        res = compare(sketch_bin(p, d.k, d.scaled), d)
    assert 94.5 < res.best.ani < 96.0, res.best.ani
    assert "ani_near_cutoff" in res.flags


def test_mostly_short_contigs_not_assessed(db, genomes, tmp_path):
    """ANI-1: 120 kb of A in 10 kb contigs plus 480 kb of unrelated 1.5 kb contigs (too short to
    assess, under 10 sampled words). Only 20% of the bin is assessed, so it is not_assessed, not a
    known species (it was known_species with AF about 58 before); AF stays over the assessed bp."""
    rng = random.Random(21)
    a = genomes["A"]
    contigs = [a[i:i + 10_000] for i in range(0, 120_000, 10_000)]
    contigs += [rand_seq(rng, 1500) for _ in range(320)]
    p = write_fasta(tmp_path / "short.fa", contigs)
    with Database(db) as d:
        res = compare(sketch_bin(p, d.k, d.scaled), d)
    assert res.assessed_pct < 50
    assert res.call == "not_assessed" and "low_assessed_fraction" in res.flags
    assert res.best is not None and res.best.af_query > 50   # over the assessed windows


def test_fragmented_identical_bin_not_assessed(db, genomes, tmp_path):
    """A bin of 1.0-2.0 kb pieces identical to refA: most windows are too sparse to assess. It is
    not_assessed, not no_close_genome (AF over the whole bin read about 22); with the assessed-share
    floor lowered, it is a known species."""
    rng = random.Random(22)
    a = genomes["A"]
    contigs, i = [], 0
    while i < len(a):
        n = rng.randint(1000, 2000)
        contigs.append(a[i:i + n])
        i += n
    p = write_fasta(tmp_path / "frag.fa", contigs)
    with Database(db) as d:
        b = sketch_bin(p, d.k, d.scaled)
        res = compare(b, d)
        low = compare(b, d, min_assessed_pct=10)
    assert res.call == "not_assessed" and "low_assessed_fraction" in res.flags, (res.call, res.assessed_pct)
    assert res.best is not None and res.best.af_query > 90
    assert 15 < res.assessed_pct < 30
    assert low.call == "known_species" and "low_assessed_fraction" not in low.flags
def test_cli_search_shows_ncbi_flag(db, genomes, tmp_path):
    """A reference NCBI marks atypical (e.g. contaminated) is named in ani.tsv and ani_hits.tsv."""
    import shutil
    d = tmp_path / "db"
    shutil.copytree(db, d)
    (d / "catalog_all.tsv").write_text(
        "id\tatypical\tatypical_reasons\n"
        "refA\tyes\tcontaminated; genome length too large\n"
        "refB\t\t\n", encoding="utf-8")
    out = tmp_path / "out"
    assert main(["search", "--db", str(d), "--bins", str(genomes["bins"]), "--out", str(out)]) == 0
    rows = {r["bin"]: r for r in read_tsv(out / "ani.tsv")}
    assert rows["div1"]["best_ref"] == "refA"
    assert rows["div1"]["best_ref_ncbi_flag"] == "contaminated; genome length too large"
    assert rows["unrelated"]["best_ref_ncbi_flag"] == ""
    assert list(rows["div1"])[-4:-2] == ["best_ref_ncbi_flag", "genus_not_compared"]   # appended in this order
    assert list(rows["div1"])[-2:] == ["second_closer_pct", "mix_with"]
    hits = read_tsv(out / "ani_hits.tsv")
    assert hits and all(h["ncbi_flag"] == ("contaminated; genome length too large" if h["ref"] == "refA" else "")
                        for h in hits)


def test_ncbi_flag_without_reasons_and_without_catalog(db, tmp_path):
    from genome_ani.catalog import ncbi_flags
    assert ncbi_flags(db) == {}                              # local genomes: no catalog
    (tmp_path / "catalog.tsv").write_text("id\tatypical\nGCA_1\tyes\nGCA_2\t\n", encoding="utf-8")
    assert ncbi_flags(tmp_path) == {"GCA_1": "atypical"}     # older catalogs: no reasons column


def test_two_species_mix(genomes, tmp_path):
    """Two sister species (4.5% apart) both in the catalog. A bin with 40% of its windows from the
    sister is flagged two_species_mix, naming it; a pure bin of either is not (a pure genome sits
    evenly between them)."""
    rng = random.Random(31)
    a = genomes["A"]
    c = mutate(rng, a, 0.045)
    d = tmp_path / "db"
    sketch_dir(d).mkdir(parents=True)
    for name, org, seq in (("refA", "Chlorella testensis", a), ("refC", "Chlorella sororia", c)):
        p = write_fasta(tmp_path / f"{name}.fa", fragment(rng, seq, 50_000, 200_000))
        sketch_fasta(p, name, meta={"organism": org, "group": "Chlorophyta"}).write(sketch_dir(d) / f"{name}.gsk")
    build_index(d)
    mix = mutate(rng, a[:360_000], 0.01) + mutate(rng, c[360_000:], 0.01)
    bins = {"mix": mix, "pureA": mutate(rng, a, 0.01), "pureC": mutate(rng, c, 0.01)}
    with Database(d) as db_:
        res = {n: compare(sketch_bin(write_fasta(tmp_path / f"{n}.fa", fragment(rng, s)), db_.k, db_.scaled), db_)
               for n, s in bins.items()}
    assert "two_species_mix" in res["mix"].flags, res["mix"].second_closer_pct
    assert res["mix"].second_closer_pct > 25 and res["mix"].mix_with == "Chlorella sororia"
    for n in ("pureA", "pureC"):
        assert "two_species_mix" not in res[n].flags and res[n].second_closer_pct < 5, (n, res[n].second_closer_pct)
