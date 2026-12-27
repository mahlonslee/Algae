"""The nucleotide stage of the host veto: host_filter's k-mer screen (--host-screen)."""

import pytest
from conftest import Scenario, clean_alga

from euk_qc.cli import main
from euk_qc.readers import read_host_screen

HEADER = "contig\tbin\tlength\tsampled\thost_hits\tcontainment\thost\tcall\tall_hosts\n"


def screen_file(root, rows):
    """rows: (contig, sampled, hits, host)"""
    root.mkdir(parents=True, exist_ok=True)
    p = root / "host_screen.tsv"
    with open(p, "w") as fh:
        fh.write(HEADER)
        for cid, sampled, hits, host in rows:
            cont = hits / sampled if sampled else 0
            fh.write(f"{cid}\tbin1\t0\t{sampled}\t{hits}\t{cont:.4f}\t{host if hits else ''}\t"
                     f"{'host' if cont >= 0.3 else 'clean'}\t\n")
    return p


def test_non_coding_host_contigs_are_removed(tmp_root):
    s = clean_alga(completeness=80)
    # coral repeats and intergenic DNA: no protein hits at all, Tiara says eukarya
    for i in range(4):
        s.contig(f"coral_nc_{i}", 150_000, 8.0, tiara=("eukarya", "n/a"))
    s.contig("weak_match", 100_000, 30.0, tiara=("eukarya", "n/a"))
    tsv = screen_file(tmp_root, [(f"coral_nc_{i}", 1500, 1300, "acropora") for i in range(4)]
                      + [("weak_match", 1000, 120, "acropora"), ("alg_3", 2500, 1, "acropora")])
    r = s.run(tmp_root, "--host-screen", str(tsv))
    c = r["_contigs"]
    assert all(c[f"coral_nc_{i}"] == "host" for i in range(4))
    assert c["weak_match"] == "eukaryote"        # 12% containment: below the 30% default
    assert c["alg_3"] == "eukaryote"
    assert r["removed_host_bp"] == 600_000 and r["removed_host_kmer_bp"] == 600_000
    assert r["host_veto"] is None and r["tier"] == "MQ"
    rows = (r["_out"] / "bin1.contigs.tsv").read_text().splitlines()
    assert rows[0].endswith("\thost_kmers")
    line = next(l for l in rows if l.startswith("coral_nc_0\t"))
    assert "matches host genome acropora" in line and line.endswith("acropora:1300/1500")
    assert "coral_nc_0" in (r["_out"] / "bin1.removed.fa").read_text()

    # without the screen the same contigs stay in the nuclear bin
    r0 = Scenario.run(s, tmp_root / "no_screen")
    assert r0["_contigs"]["coral_nc_0"] == "eukaryote" and r0["removed_host_bp"] == 0


def test_host_mitochondrion_is_not_kept_as_the_algas(tmp_root):
    s = clean_alga(completeness=80)
    s.contig("host_mt", 18_000, 900.0, tiara=("organelle", "mitochondrion"), circular=True)
    r = s.run(tmp_root, "--host-screen", str(screen_file(tmp_root, [("host_mt", 180, 170, "acropora")])))
    assert r["_contigs"]["host_mt"] == "host"
    assert r["mitochondrion_bp"] == 0

    r0 = Scenario.run(s, tmp_root / "no_screen")
    assert r0["_contigs"]["host_mt"] == "mitochondrion"


def test_algal_genes_guard_a_contaminated_host_reference(tmp_root):
    s = clean_alga(completeness=80)
    # alg_0 carries Chlamydomonas votes; pretend the coral assembly holds a copy of it
    r = s.run(tmp_root, "--host-screen", str(screen_file(tmp_root, [("alg_0", 2500, 2400, "acropora")])))
    assert r["_contigs"]["alg_0"] == "eukaryote"
    assert r["removed_host_bp"] == 0
    assert any(f.startswith("host_reference_conflict: 1 contig(s)") and "acropora" in f for f in r["flags"])

    cfg = tmp_root / "p.json"
    cfg.write_text('{"host_kmer_algal_guard": false}')
    r2 = Scenario.run(s, tmp_root / "no_guard", "--host-screen", str(tmp_root / "host_screen.tsv"),
                      "--config", str(cfg))
    assert r2["_contigs"]["alg_0"] == "host"
    assert not any(f.startswith("host_reference_conflict") for f in r2["flags"])


def test_bin_made_mostly_of_host_genome_is_vetoed(tmp_root):
    s = Scenario()
    s.contig("alg_0", 300_000, 30.0, taxon="chlamy", tiara=("eukarya", "n/a"), markers=30)
    for i in range(6):
        s.contig(f"sponge_{i}", 200_000, 30.0, tiara=("eukarya", "n/a"))
    tsv = screen_file(tmp_root, [(f"sponge_{i}", 2000, 1900, "amphimedon") for i in range(6)])
    r = s.run(tmp_root, "--host-screen", str(tsv))
    assert r["tier"] == "rejected"
    assert r["host_veto"] == "80% of the bin is host DNA"


def test_host_contigs_do_not_set_nuclear_depth(tmp_root):
    s = Scenario()
    for i in range(3):
        s.contig(f"alg_{i}", 200_000, 40.0, taxon="chlamy", tiara=("eukarya", "n/a"), markers=10)
    for i in range(5):
        s.contig(f"host_{i}", 200_000, 5.0, tiara=("eukarya", "n/a"))
    tsv = screen_file(tmp_root, [(f"host_{i}", 2000, 1900, "hydra") for i in range(5)])
    r = s.run(tmp_root, "--host-screen", str(tsv))
    assert r["nuclear_depth"] == 40.0


def test_read_host_screen_and_bad_table(tmp_root):
    tsv = screen_file(tmp_root, [("a", 100, 50, "human"), ("b", 100, 0, ""), ("c", 0, 0, "")])
    got = read_host_screen(tsv)
    assert set(got) == {"a"} and got["a"].host == "human" and got["a"].containment == 0.5
    bad = tmp_root / "bad.tsv"
    bad.write_text("contig\tfoo\nx\t1\n")
    s = clean_alga()
    s.write(tmp_root)
    rc = main(["run", "--bins", str(tmp_root / "bins"), "--out", str(tmp_root / "o"),
               "--host-screen", str(bad)])
    assert rc == 2


def test_containment_is_recomputed_from_the_counts_not_the_rounded_column(tmp_root):
    # HF-4: 602/2007 = 0.29995 is written as 0.3000; host_filter calls it clean, and so must euk_qc
    tsv = screen_file(tmp_root, [("edge", 2007, 602, "acropora"), ("over", 2000, 600, "acropora")])
    got = read_host_screen(tsv)
    assert got["edge"].containment == 602 / 2007 < 0.3
    assert got["over"].containment == 0.3
    s = clean_alga(completeness=80)
    s.contig("edge", 250_000, 30.0, tiara=("eukarya", "n/a"))
    s.contig("over", 250_000, 30.0, tiara=("eukarya", "n/a"))
    c = s.run(tmp_root, "--host-screen", str(tsv))["_contigs"]
    assert c["edge"] == "eukaryote" and c["over"] == "host"


def test_host_screen_round_trip_agrees_with_host_filter(tmp_root):
    screen = pytest.importorskip("host_filter.screen")
    rows = [screen.ContigResult("edge", "bin1", 250_000, 2007, 602, 602 / 2007, "acropora", "clean", ""),
            screen.ContigResult("over", "bin1", 250_000, 2000, 600, 0.3, "acropora", "host", "")]
    p = tmp_root / "host_screen.tsv"
    screen.write_table(p, rows)
    got = read_host_screen(p)
    for r in rows:
        assert (got[r.contig].containment >= screen.DEFAULT_MIN_CONTAINMENT) == (r.call == "host")


def test_a_second_screen_with_a_weaker_match_does_not_hide_the_host(tmp_root):
    # two screen files, one per host genome: the last one read used to replace the first
    s = clean_alga(completeness=80)
    s.contig("coral_nc", 150_000, 8.0, tiara=("eukarya", "n/a"))
    coral = screen_file(tmp_root / "a", [("coral_nc", 1500, 1300, "acropora")])
    # 2 of 2 k-mers is 100% containment but too few to call: it must not outrank the real match
    human = screen_file(tmp_root / "b", [("coral_nc", 2, 2, "human")])
    for i, order in enumerate(((coral, human), (human, coral))):
        r = s.run(tmp_root / str(i), "--host-screen", *map(str, order))
        assert r["_contigs"]["coral_nc"] == "host" and r["removed_host_kmer_bp"] == 150_000
