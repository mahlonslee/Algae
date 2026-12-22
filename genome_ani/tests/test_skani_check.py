"""skani-check: a pyskani second opinion on bins near the species line. It adds a file and a
flag; ani.tsv and its calls are never changed."""

from __future__ import annotations

import random
import types

import pytest

from conftest import fragment, mutate, ncbi_zip, rand_seq, write_fasta
from genome_ani.cli import main
from genome_ani.db import read_tsv, write_tsv
from genome_ani.search import BIN_COLUMNS, HIT_COLUMNS
from genome_ani.skani_check import (FLAG_AGREES, FLAG_SAYS_KNOWN, FLAG_SAYS_NEW, FLAG_UNCHECKED, judge,
                                    refs_for, selected_bins, skani_check)


def _ani_dir(tmp_path, bins, hits):
    d = tmp_path / "ani"
    d.mkdir()
    write_tsv(d / "ani.tsv", BIN_COLUMNS, bins)
    write_tsv(d / "ani_hits.tsv", HIT_COLUMNS, hits)
    return d


class FakeSkani:
    """Stands in for pyskani: identity and fractions come from a table (bin, ref) -> (ani, af_q, af_r)."""

    __version__ = "fake"

    def __init__(self, table):
        self.table = table
        self.sketched = []

    def Database(self, compression=125):
        fake = self

        class DB:
            def __init__(self):
                self.refs = []

            def sketch(self, name, *seqs):
                assert seqs
                self.refs.append(name)
                fake.sketched.append(name)

            def query(self, name, *seqs):
                out = []
                for ref in self.refs:
                    v = fake.table.get((name, ref))
                    if v:
                        out.append(types.SimpleNamespace(reference_name=ref, identity=v[0] / 100,
                                                         query_fraction=v[1] / 100, reference_fraction=v[2] / 100))
                return out
        return DB()


def test_judge():
    assert judge("known_species", {"ani": 95.4, "af_query": 80}, min_ani=95, min_af=25) == ("known_species", FLAG_AGREES)
    assert judge("known_species", {"ani": 94.6, "af_query": 80}, min_ani=95, min_af=25) == \
        ("below_species_line", FLAG_SAYS_NEW)
    assert judge("known_species", {"ani": 96.0, "af_query": 10}, min_ani=95, min_af=25)[1] == FLAG_SAYS_NEW
    assert judge("known_species", None, min_ani=95, min_af=25) == ("no_hit", FLAG_SAYS_NEW)
    assert judge("new_species", {"ani": 95.2, "af_query": 60}, min_ani=95, min_af=25)[1] == FLAG_SAYS_KNOWN
    assert judge("new_species", {"ani": 93.0, "af_query": 60}, min_ani=95, min_af=25)[1] == FLAG_AGREES


def test_selection_and_refs():
    rows = [{"bin": "a", "flags": "ani_near_cutoff", "best_ref": "GCA_1"},
            {"bin": "b", "flags": "", "best_ref": "GCA_2"},
            {"bin": "c", "flags": "two_species_at_95,ani_near_cutoff", "best_ref": "GCA_3"},
            {"bin": "d", "flags": "", "best_ref": ""}]
    assert [r["bin"] for r in selected_bins(rows)] == ["a", "c"]
    assert [r["bin"] for r in selected_bins(rows, every=True)] == ["a", "b", "c"]
    hits = [{"bin": "a", "ref": "GCA_1", "ani": "95.4"}, {"bin": "a", "ref": "GCA_9", "ani": "94.8"},
            {"bin": "a", "ref": "GCA_1", "ani": "95.0"},          # a second row for the same reference
            {"bin": "a", "ref": "GCA_7", "ani": "91.0"},          # too far under the line
            {"bin": "b", "ref": "GCA_8", "ani": "99"}]
    assert [h["ref"] for h in refs_for(rows[0], hits)] == ["GCA_1", "GCA_9"]
    assert [h["ref"] for h in refs_for(rows[0], hits, max_refs=1)] == ["GCA_1"]


def test_check_downloads_once_and_leaves_ani_tsv(tmp_path):
    rng = random.Random(3)
    bins_dir = tmp_path / "bins"
    bins_dir.mkdir()
    for b in ("near", "far", "plain"):
        write_fasta(bins_dir / f"{b}.fa", [rand_seq(rng, 3000)])
    bins = [
        {"bin": "near", "call": "known_species", "ani": "95.40", "af_query": "80.0", "best_ref": "GCA_000001.1",
         "best_organism": "Alga one", "flags": "ani_near_cutoff"},
        {"bin": "far", "call": "new_species", "ani": "94.50", "af_query": "70.0", "best_ref": "GCA_000002.1",
         "flags": "ani_near_cutoff"},
        {"bin": "plain", "call": "known_species", "ani": "99.50", "af_query": "99.0", "best_ref": "GCA_000003.1",
         "flags": ""},
    ]
    hits = [{"bin": "near", "rank": 1, "ref": "GCA_000001.1", "organism": "Alga one", "ani": "95.40", "af_query": "80"},
            {"bin": "near", "rank": 2, "ref": "local_genome", "organism": "Alga two", "ani": "94.00", "af_query": "50"},
            {"bin": "far", "rank": 1, "ref": "GCA_000002.1", "organism": "Alga three", "ani": "94.50", "af_query": "70"}]
    d = _ani_dir(tmp_path, bins, hits)
    before = (d / "ani.tsv").read_bytes()
    gdir = tmp_path / "genomes"
    calls = []

    def download(acc, dest):
        calls.append(acc)
        dest.write_bytes(ncbi_zip(acc, [rand_seq(rng, 2000)]))

    fake = FakeSkani({("near", "GCA_000001.1"): (94.2, 85.0, 80.0),
                      ("far", "GCA_000002.1"): (95.6, 75.0, 70.0)})
    r = skani_check(d, list(bins_dir.glob("*.fa")), gdir, download=download, pyskani_module=fake, log=lambda m: None)
    assert r["flags"] == {FLAG_SAYS_NEW: 1, FLAG_SAYS_KNOWN: 1}
    rows = {x["bin"]: x for x in read_tsv(d / "skani_check.tsv")}
    assert set(rows) == {"near", "far"}                      # the unflagged bin is not re-measured
    assert rows["near"]["skani_ani"] == "94.20" and rows["near"]["skani_call"] == "below_species_line"
    assert rows["near"]["refs_missing"] == "local_genome"   # not an NCBI accession, not in genomes-dir
    assert rows["far"]["skani_call"] == "known_species"
    assert (d / "ani.tsv").read_bytes() == before            # calls untouched
    assert sorted(calls) == ["GCA_000001.1", "GCA_000002.1"]
    # a second run reuses the kept genomes, and finds an added one by name
    write_fasta(gdir / "local_genome.fa", [rand_seq(rng, 2000)])
    calls.clear()
    skani_check(d, list(bins_dir.glob("*.fa")), gdir, download=download, pyskani_module=fake, log=lambda m: None)
    assert calls == []
    rows = {x["bin"]: x for x in read_tsv(d / "skani_check.tsv")}
    assert rows["near"]["refs_checked"] == "2" and rows["near"]["refs_missing"] == ""


def test_unchecked_without_pyskani_or_reference(tmp_path, monkeypatch):
    bins_dir = tmp_path / "bins"
    bins_dir.mkdir()
    write_fasta(bins_dir / "x.fa", ["ACGT" * 500])
    d = _ani_dir(tmp_path, [{"bin": "x", "call": "known_species", "ani": "95.1", "best_ref": "GCA_000009.1",
                             "flags": "ani_near_cutoff"}], [])

    def broken(acc, dest):
        raise OSError("network down")

    r = skani_check(d, [bins_dir / "x.fa"], tmp_path / "g", download=broken, pyskani_module=FakeSkani({}),
                    log=lambda m: None)
    assert r["flags"] == {FLAG_UNCHECKED: 1}
    row = read_tsv(d / "skani_check.tsv")[0]
    assert row["refs_missing"] == "GCA_000009.1" and "no reference" in row["note"]
    import builtins
    real_import = builtins.__import__

    def no_pyskani(name, *a, **k):
        if name == "pyskani":
            raise ImportError(name)
        return real_import(name, *a, **k)
    monkeypatch.setattr(builtins, "__import__", no_pyskani)
    skani_check(d, [bins_dir / "x.fa"], tmp_path / "g", log=lambda m: None)
    assert "not installed" in read_tsv(d / "skani_check.tsv")[0]["note"]


def test_real_pyskani_reads_a_sister_species_under_the_line(tmp_path, capsys):
    """With real pyskani: a bin 6% diverged from its reference (true ANI 94) that genome_ani had
    called known_species near the line gets skani_says_new; an identical bin agrees."""
    pytest.importorskip("pyskani")
    rng = random.Random(11)
    ref = rand_seq(rng, 1_500_000)
    gdir = tmp_path / "genomes"
    gdir.mkdir()
    write_fasta(gdir / "GCA_000100.1.fa", fragment(rng, ref, 20000, 60000))
    bins_dir = tmp_path / "bins"
    bins_dir.mkdir()
    write_fasta(bins_dir / "sister.fa", fragment(rng, mutate(rng, ref, 0.06), 5000, 40000))
    write_fasta(bins_dir / "same.fa", fragment(rng, mutate(rng, ref, 0.002), 5000, 40000))
    row = {"call": "known_species", "ani": "95.30", "af_query": "90", "best_ref": "GCA_000100.1",
           "flags": "ani_near_cutoff"}
    d = _ani_dir(tmp_path, [{"bin": "sister", **row}, {"bin": "same", **row}],
                 [{"bin": b, "rank": 1, "ref": "GCA_000100.1", "ani": "95.30", "af_query": "90"}
                  for b in ("sister", "same")])
    assert main(["skani-check", "--ani-dir", str(d), "--bins", str(bins_dir), "--genomes-dir", str(gdir),
                 "--no-download"]) == 0
    assert "ani.tsv unchanged" in capsys.readouterr().out
    rows = {x["bin"]: x for x in read_tsv(d / "skani_check.tsv")}
    assert rows["sister"]["flag"] == FLAG_SAYS_NEW
    assert 92.5 < float(rows["sister"]["skani_ani"]) < 95.0
    assert rows["same"]["flag"] == FLAG_AGREES and float(rows["same"]["skani_ani"]) > 99
