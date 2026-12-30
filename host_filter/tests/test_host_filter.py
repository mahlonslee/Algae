import gzip
import zlib

import pytest
from conftest import mutate, rand_seq, revcomp, write_fasta

from host_filter.cli import main
from host_filter.screen import read_table, screen
from host_filter.sketch import Sketch, build, hash_sequence, threshold


# ----------------------------------------------------------------------------- sketch

def test_sketch_round_trip_and_values(tmp_path, host_fasta):
    sk = build([host_fasta], "coral", scaled=50)
    assert sk.meta["sequences"] == 2 and sk.meta["bp"] == 600_000
    # about one k-mer in 50 is kept
    assert 600_000 / 50 * 0.8 < len(sk) < 600_000 / 50 * 1.2
    vals = list(sk.values)
    assert vals == sorted(set(vals))
    assert all((v >> 32) < threshold(50) for v in vals)
    sk.write(tmp_path / "c.hsk")
    back = Sketch.read(tmp_path / "c.hsk")
    assert (back.name, back.k, back.scaled) == ("coral", 21, 50)
    assert list(back.values) == vals
    assert back.meta["bp"] == 600_000


def test_hash_is_strand_independent_and_case_insensitive():
    s = rand_seq(5_000, 3)
    lim = threshold(10)
    fwd = set(hash_sequence(s, 21, lim))
    assert fwd == set(hash_sequence(revcomp(s), 21, lim))
    assert fwd == set(hash_sequence(s.lower(), 21, lim))
    # the top 32 bits are the CRC-32 of the canonical k-mer
    kmer = min(s[:21], revcomp(s[:21])).encode()
    if zlib.crc32(kmer) < lim:
        assert any(v >> 32 == zlib.crc32(kmer) for v in fwd)


def test_ambiguous_bases_split_kmers():
    s = rand_seq(3_000, 4)
    with_n = s[:1500] + "N" + s[1501:]
    lim = threshold(1)
    a = set(hash_sequence(s, 21, lim))
    b = set(hash_sequence(with_n, 21, lim))
    assert b < a
    assert len(a) - len(b) <= 21


def test_low_complexity_kmers_are_never_kept():
    lim = threshold(1)   # keep everything that is complex enough
    assert not set(hash_sequence("AT" * 500, 21, lim))
    assert not set(hash_sequence("A" * 500, 21, lim))
    assert not set(hash_sequence("CAG" * 300, 21, lim))
    assert set(hash_sequence(rand_seq(200, 9), 21, lim))


def test_parallel_build_matches_serial(tmp_path, host_fasta, monkeypatch):
    import host_filter.sketch as sketch_mod
    monkeypatch.setattr(sketch_mod, "CHUNK_BP", 50_000)   # many chunks, cut inside sequences
    serial = build([host_fasta], "h", scaled=20, threads=1)
    par = build([host_fasta], "h", scaled=20, threads=3)
    assert list(serial.values) == list(par.values)
    monkeypatch.setattr(sketch_mod, "CHUNK_BP", 10_000_000)
    whole = build([host_fasta], "h", scaled=20)
    assert list(whole.values) == list(serial.values)    # no k-mer lost at chunk cuts


def test_gzipped_reference_and_exclude(tmp_path, host_genome):
    p = tmp_path / "host.fa.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(f">chr1\n{host_genome[:300_000]}\n>symbiont_ctg\n{host_genome[300_000:]}\n")
    full = build([p], "h", scaled=50)
    part = build([p], "h", scaled=50, exclude={"symbiont_ctg"})
    assert part.meta["excluded_sequences"] == 1 and part.meta["excluded_bp"] == 300_000
    assert 0.4 < len(part) / len(full) < 0.6


def test_bad_sketch_files(tmp_path, host_fasta):
    (tmp_path / "x.hsk").write_bytes(b"not a sketch\n")
    with pytest.raises(ValueError, match="not a host sketch"):
        Sketch.read(tmp_path / "x.hsk")
    sk = build([host_fasta], "h", scaled=50)
    sk.write(tmp_path / "t.hsk")
    data = (tmp_path / "t.hsk").read_bytes()
    (tmp_path / "t.hsk").write_bytes(data[:-80])
    with pytest.raises(ValueError, match="truncated"):
        Sketch.read(tmp_path / "t.hsk")


# ----------------------------------------------------------------------------- screen

@pytest.fixture
def contigs(tmp_path, host_genome):
    alga = rand_seq(400_000, 99)
    chunk = host_genome[100_000:110_000]
    recs = {
        "host_exact": chunk,
        "host_rc": revcomp(host_genome[200_000:210_000]),
        "host_99": mutate(host_genome[300_000:310_000], 0.01, 1),
        "host_97": mutate(host_genome[320_000:330_000], 0.03, 2),
        "host_90": mutate(host_genome[340_000:350_000], 0.10, 3),
        "host_short_1kb": host_genome[500_000:501_000],
        "alga_1": alga[:50_000],
        "alga_2": alga[50_000:60_000],
        "chimera_70_30": alga[100_000:107_000] + host_genome[150_000:153_000],
        "with_ns": host_genome[400_000:405_000] + "N" * 100 + host_genome[405_100:410_000],
        "tiny": host_genome[1:15],
    }
    bin1 = write_fasta(tmp_path / "bin.1.fa", [(f"{k} depth=30.0", v) for k, v in recs.items()])
    bin2 = write_fasta(tmp_path / "bin.2.fa", [("b2_alga depth=12", alga[200_000:400_000]),
                                               ("b2_host depth=3", host_genome[10_000:40_000])])
    return tmp_path, bin1, bin2


def test_screen_calls(contigs, host_fasta):
    root, bin1, bin2 = contigs
    sk = build([host_fasta], "coral", scaled=20)
    res = {r.contig: r for r in screen([bin1, bin2], [sk])}
    calls = {k: r.call for k, r in res.items()}
    for host in ("host_exact", "host_rc", "host_99", "host_97", "host_short_1kb", "with_ns", "b2_host"):
        assert calls[host] == "host", (host, res[host])
        assert res[host].host == "coral"
    assert res["host_exact"].containment == 1.0
    assert res["host_99"].containment > 0.7
    assert 0.35 < res["host_97"].containment < 0.7
    # 90% identity is too far for exact k-mers: left to euk_qc's protein votes
    assert calls["host_90"] == "clean" and res["host_90"].containment < 0.25
    for alga in ("alga_1", "alga_2", "b2_alga"):
        assert calls[alga] == "clean" and res[alga].host_hits == 0
    assert calls["chimera_70_30"] == "host"     # 30% host is enough at the default 0.3 ...
    assert 0.2 < res["chimera_70_30"].containment < 0.4
    assert calls["tiny"] == "unassessed"
    assert res["b2_host"].bin == "bin.2"


def test_screen_min_containment(contigs, host_fasta):
    root, bin1, bin2 = contigs
    sk = build([host_fasta], "coral", scaled=20)
    res = {r.contig: r for r in screen([bin1], [sk], min_containment=0.5)}
    assert res["chimera_70_30"].call == "clean"   # ... but not at 0.5
    assert res["host_97"].call in ("host", "clean")
    assert res["host_exact"].call == "host"


def test_two_hosts_with_different_scales(tmp_path, contigs, host_genome):
    root, bin1, _ = contigs
    human = rand_seq(200_000, 77)
    coral = build([write_fasta(tmp_path / "coral.fa", [("c", host_genome)])], "coral", scaled=40)
    hum = build([write_fasta(tmp_path / "human.fa", [("h", human)])], "human", scaled=10)
    extra = write_fasta(tmp_path / "bin.3.fa", [("human_ctg", human[5_000:15_000])])
    res = {r.contig: r for r in screen([bin1, extra], [coral, hum])}
    assert res["human_ctg"].call == "host" and res["human_ctg"].host == "human"
    assert res["host_exact"].host == "coral"
    # each host is judged at its own scale: about 10000/40 sampled for coral
    assert 150 < res["host_exact"].sampled < 350
    assert res["alga_1"].call == "clean" and res["alga_1"].host == ""


def test_screen_rejects_mixed_k_and_duplicate_ids(tmp_path, contigs, host_fasta):
    root, bin1, _ = contigs
    a = build([host_fasta], "a", k=21, scaled=50)
    b = build([host_fasta], "b", k=25, scaled=50)
    with pytest.raises(ValueError, match="different k"):
        screen([bin1], [a, b])
    dup = write_fasta(tmp_path / "dup.fa", [("alga_1", "ACGT" * 100)])
    with pytest.raises(ValueError, match="occurs twice"):
        screen([bin1, dup], [a])


def test_parallel_screen_matches_serial(contigs, host_fasta, monkeypatch):
    import host_filter.screen as screen_mod
    monkeypatch.setattr(screen_mod, "GROUP_BP", 20_000)
    root, bin1, bin2 = contigs
    sk = build([host_fasta], "coral", scaled=20)
    a = {r.contig: (r.sampled, r.host_hits, r.call) for r in screen([bin1, bin2], [sk])}
    b = {r.contig: (r.sampled, r.host_hits, r.call) for r in screen([bin1, bin2], [sk], threads=2)}
    assert a == b


# ----------------------------------------------------------------------------- command line

def test_cli_end_to_end(tmp_path, contigs, host_fasta, capsys):
    root, bin1, bin2 = contigs
    hsk = tmp_path / "db folder" / "coral.hsk"
    hsk.parent.mkdir()
    assert main(["build", "--fasta", str(host_fasta), "--name", "coral", "--out", str(hsk),
                 "--scaled", "20"]) == 0
    assert main(["info", str(hsk)]) == 0
    assert '"name": "coral"' in capsys.readouterr().out
    out = tmp_path / "screen out" / "host_screen.tsv"
    clean = tmp_path / "clean"
    assert main(["screen", "--contigs", str(root / "bin.*.fa"), "--sketch", str(hsk),
                 "--out", str(out), "--clean-dir", str(clean)]) == 0
    table = read_table(out)
    assert table["host_exact"].call == "host" and table["alga_1"].call == "clean"
    bins = (out.parent / "host_screen.bins.tsv").read_text().splitlines()
    assert bins[0].startswith("bin\tcontigs\tbp\thost_contigs")
    row2 = dict(zip(bins[0].split("\t"), next(l for l in bins if l.startswith("bin.2\t")).split("\t")))
    assert row2["host_bp"] == "30000" and row2["top_host"] == "coral"
    kept = (clean / "bin.2.fa").read_text()
    assert ">b2_alga depth=12" in kept and "b2_host" not in kept    # headers (depth) kept whole
    assert ">b2_host depth=3" in (clean / "bin.2.host.fa").read_text()


def test_cli_exclude_file_with_bom(tmp_path, host_genome):
    """HF-2: a list saved by PowerShell 5.1 starts with a BOM; its first id must still match."""
    fa = tmp_path / "host.fa"
    fa.write_text(f">chr1\n{host_genome[:300_000]}\n>symbiont_ctg\n{host_genome[300_000:]}\n")
    ids = tmp_path / "ids.txt"
    ids.write_text("symbiont_ctg\n", encoding="utf-8-sig")
    hsk = tmp_path / "h.hsk"
    assert main(["build", "--fasta", str(fa), "--name", "h", "--out", str(hsk),
                 "--scaled", "50", "--exclude", str(ids)]) == 0
    assert Sketch.read(hsk).meta["excluded_sequences"] == 1


def test_cli_exclude_ids_not_in_reference(tmp_path, host_genome, capsys):
    """HF-3: ids that name no reference sequence are reported; if none matches, build fails."""
    fa = tmp_path / "host.fa"
    fa.write_text(f">chr1\n{host_genome[:300_000]}\n>symbiont_ctg\n{host_genome[300_000:]}\n")
    hsk = tmp_path / "h.hsk"
    some = tmp_path / "some.txt"
    some.write_text("# header\nsymbiont_ctg\tx\nbin_ctg_1\nbin_ctg_2\n")
    assert main(["build", "--fasta", str(fa), "--name", "h", "--out", str(hsk),
                 "--scaled", "50", "--exclude", str(some)]) == 0
    err = capsys.readouterr().err
    assert "WARNING: 2 of 3 ids" in err and "bin_ctg_1, bin_ctg_2" in err
    meta = Sketch.read(hsk).meta
    assert meta["excluded_sequences"] == 1 and meta["exclude_not_found"] == 2

    none = tmp_path / "none.txt"
    none.write_text("bin_ctg_1\nbin_ctg_2\n")
    hsk2 = tmp_path / "h2.hsk"
    assert main(["build", "--fasta", str(fa), "--name", "h", "--out", str(hsk2),
                 "--scaled", "50", "--exclude", str(none)]) == 2
    assert "no id in the exclude list was found" in capsys.readouterr().err
    assert not hsk2.exists()

    empty = tmp_path / "empty.txt"
    empty.write_text("# only a header\n")
    assert main(["build", "--fasta", str(fa), "--name", "h", "--out", str(hsk2),
                 "--scaled", "50", "--exclude", str(empty)]) == 0
    assert "WARNING" not in capsys.readouterr().err


def test_cli_errors(tmp_path, contigs, capsys):
    root, bin1, _ = contigs
    (tmp_path / "bad.hsk").write_bytes(b"junk")
    assert main(["screen", "--contigs", str(bin1), "--sketch", str(tmp_path / "bad.hsk"),
                 "--out", str(tmp_path / "o.tsv")]) == 2
    assert "not a host sketch" in capsys.readouterr().err
    assert main(["screen", "--contigs", str(tmp_path / "missing.fa"), "--sketch", str(tmp_path / "bad.hsk"),
                 "--out", str(tmp_path / "o.tsv")]) == 2


def test_qualifying_host_beats_a_coarse_sketch_with_a_tiny_sample(tmp_path, host_genome):
    # the same genome sketched coarsely (A) and finely (B): A can show 2/2 on a short contig,
    # which must not hide B's qualifying 17/28
    coarse = build([write_fasta(tmp_path / "a.fa", [("a", host_genome)])], "A", scaled=1000)
    fine = build([write_fasta(tmp_path / "b.fa", [("b", host_genome)])], "B", scaled=100)
    recs, i = [], 0
    for start in range(0, 590_000, 3_000):
        recs.append((f"c{i}", mutate(host_genome[start:start + 3_000], 0.02, i)))
        i += 1
    f = write_fasta(tmp_path / "bin.fa", recs)
    alone = {r.contig: r for r in screen([f], [fine])}
    both = {r.contig: r for r in screen([f], [coarse, fine])}
    for cid, r in alone.items():
        if r.call == "host":
            assert both[cid].call == "host", (cid, both[cid])
    assert sum(r.call == "host" for r in alone.values()) > 100


def test_clean_dir_never_overwrites_inputs(tmp_path, contigs, host_fasta, capsys):
    root, bin1, _ = contigs
    hsk = tmp_path / "c.hsk"
    assert main(["build", "--fasta", str(host_fasta), "--name", "c", "--out", str(hsk)]) == 0
    before = bin1.read_bytes()
    assert main(["screen", "--contigs", str(bin1), "--sketch", str(hsk), "--out", str(tmp_path / "o.tsv"),
                 "--clean-dir", str(root)]) == 2
    assert "choose another folder" in capsys.readouterr().err
    assert bin1.read_bytes() == before
    other = tmp_path / "other"
    other.mkdir()
    write_fasta(other / "bin.1.fa", [("x1", rand_seq(2000, 1))])
    assert main(["screen", "--contigs", str(bin1), str(other / "bin.1.fa"), "--sketch", str(hsk),
                 "--out", str(tmp_path / "o.tsv"), "--clean-dir", str(tmp_path / "clean")]) == 2
    assert "would both write" in capsys.readouterr().err


def test_clean_dir_output_clashes_and_stale_host_file(tmp_path, contigs, host_fasta, capsys):
    root, bin1, bin2 = contigs
    hsk = tmp_path / "c.hsk"
    assert main(["build", "--fasta", str(host_fasta), "--name", "c", "--out", str(hsk)]) == 0
    a = tmp_path / "in"
    a.mkdir()
    write_fasta(a / "s.fa", [("s1", rand_seq(2000, 1))])
    write_fasta(a / "s.fasta", [("s2", rand_seq(2000, 2))])
    assert main(["screen", "--contigs", str(a), "--sketch", str(hsk), "--out", str(tmp_path / "o.tsv"),
                 "--clean-dir", str(tmp_path / "clean")]) == 2
    assert "s.host.fa" in capsys.readouterr().err
    b = tmp_path / "in2"
    b.mkdir()
    write_fasta(b / "BIN.1.fa", [("u1", rand_seq(2000, 3))])
    assert main(["screen", "--contigs", str(bin1), str(b / "BIN.1.fa"), "--sketch", str(hsk),
                 "--out", str(tmp_path / "o.tsv"), "--clean-dir", str(tmp_path / "clean")]) == 2
    assert "would both write" in capsys.readouterr().err
    # a host file from an earlier run is removed when this run finds no host contig
    clean = tmp_path / "clean2"
    clean.mkdir()
    (clean / "bin.2.host.fa").write_text(">old\nACGT\n")
    only_alga = tmp_path / "in3"
    only_alga.mkdir()
    write_fasta(only_alga / "bin.2.fa", [("z1", rand_seq(5000, 4))])
    assert main(["screen", "--contigs", str(only_alga), "--sketch", str(hsk), "--out", str(tmp_path / "o.tsv"),
                 "--clean-dir", str(clean)]) == 0
    assert sorted(p.name for p in clean.iterdir()) == ["bin.2.fa"]


def _ssu(tmp_path, *names):
    """One FASTA per 18S gene (public INSDC records, tests/data/ssu_18S.fa)."""
    from pathlib import Path
    from host_filter.sketch import read_fasta_bytes
    seqs = dict(read_fasta_bytes(Path(__file__).parent / "data" / "ssu_18S.fa"))
    return [write_fasta(tmp_path / f"{n}.fa", [(n, next(s for k, s in seqs.items() if k.startswith(n)).decode())])
            for n in names]


def test_green_algal_18s_is_not_plant_host(tmp_path):
    plant, chlorella, chlamy, ostreo = _ssu(tmp_path, "arabidopsis", "chlorella", "chlamydomonas", "ostreococcus")
    sk = build([plant], "plant", subtract=[build([chlorella], "chlorella")])
    calls = {r.contig.split("_")[0]: r.call for r in screen([plant, chlorella, chlamy, ostreo], [sk])}
    assert calls == {"arabidopsis": "host", "chlorella": "clean", "chlamydomonas": "clean", "ostreococcus": "clean"}


def test_subtract_on_the_command_line(tmp_path, capsys):
    plant, chlorella = _ssu(tmp_path, "arabidopsis", "chlorella")
    assert main(["build", "--fasta", str(chlorella), "--name", "alga", "--out", str(tmp_path / "a.hsk")]) == 0
    args = ["build", "--fasta", str(plant), "--name", "plant", "--out", str(tmp_path / "p.hsk")]
    assert main(args + ["--subtract", str(tmp_path / "a.hsk")]) == 0
    assert Sketch.read(tmp_path / "p.hsk").meta["subtracted"] == ["alga"]
    assert main(args + ["--scaled", "50", "--subtract", str(tmp_path / "a.hsk")]) == 2    # coarser: refused
