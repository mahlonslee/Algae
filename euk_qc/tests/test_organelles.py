"""The organelle track (`euk_qc organelles`): small bins and circles typed as
plastid or mitochondrion and paired with the right nuclear bin."""

from __future__ import annotations

import csv
import random
from pathlib import Path

from euk_qc.cli import main

LINEAGES = {
    "chlamy": "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Chlorophyceae;g__Chlamydomonas",
    "chlamy_cp": "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Chlorophyceae;g__Chlamydomonas",
    "chlamy_mt": "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Chlorophyceae;g__Chlamydomonas",
    "ostreo": "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Mamiellophyceae;g__Ostreococcus",
    "ostreo_cp": "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Mamiellophyceae;g__Ostreococcus",
    "diatom_cp": "d__Eukaryota;Sar;Stramenopiles;p__Bacillariophyta;c__Bacillariophyceae;g__Phaeodactylum",
    "synecho": "d__Bacteria;p__Cyanobacteriota;c__Cyanophyceae;g__Synechocystis",
    "rickettsia": "d__Bacteria;p__Pseudomonadota;c__Alphaproteobacteria;g__Rickettsia",
    "ecoli": "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;g__Escherichia",
    "coral_mt": "d__Eukaryota;k__Metazoa;p__Cnidaria;c__Anthozoa;g__Acropora",
    # organelle genes whose eukaryote hits scatter across phyla: the consensus stops at the
    # domain, as for the diatom and Nannochloropsis mitochondria of batch 0
    "euk_mt": "d__Eukaryota",
    "euk_cp": "d__Eukaryota",
}
SUBJECTS = {"chlamy_cp": "plastid", "chlamy_mt": "mitochondrion", "ostreo_cp": "plastid",
            "diatom_cp": "plastid", "coral_mt": "mitochondrion", "euk_mt": "mitochondrion", "euk_cp": "plastid"}

CHLAMY_BIN = "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Chlorophyceae"
OSTREO_BIN = "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Mamiellophyceae"
# what `euk_qc run` writes for a diatom bin: NCBI gives Stramenopiles no kingdom rank, so the
# lineage skips it (checked end to end in test_diatom_bin_from_run_pairs_its_plastid)
DIATOM_BIN = "d__Eukaryota;p__Bacillariophyta;c__Bacillariophyceae"


class Sample:
    def __init__(self):
        self.files: dict[str, list] = {}
        self.hits: list = []
        self.tiara: dict = {}
        self.bins: list = []
        self.rng = random.Random(3)

    def seq(self, file, cid, length, depth, *, taxa=(), loci=4, circular=False, tiara=None):
        self.files.setdefault(file, []).append((cid, length, depth, circular))
        if tiara:
            self.tiara[cid] = tiara
        for i in range(loci):
            for j, t in enumerate(taxa):
                start = 1 + i * 1500
                self.hits.append((cid, t, 80.0, 300, start, start + 899, 1e-30, 200.0 - 50 * j))
        return self

    def nuclear(self, name, lineage, depth, tier="MQ", alga="alga"):
        self.bins.append({"bin": name, "tier": tier, "alga_call": alga, "lineage": lineage,
                          "nuclear_depth": depth})
        return self

    def run(self, root: Path, *extra, subjects=True, out: Path | None = None) -> dict:
        seqs = root / "seqs"
        seqs.mkdir(parents=True)
        for name, rows in self.files.items():
            with open(seqs / f"{name}.fa", "w") as fh:
                for cid, length, depth, circ in rows:
                    fh.write(f">{cid} depth={depth}{' circular=true' if circ else ''}\n")
                    fh.write("".join(self.rng.choices("ACGT", k=length)) + "\n")
        (root / "diamond.tsv").write_text("".join("\t".join(map(str, r)) + "\t\n" for r in self.hits))
        (root / "lineages.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in LINEAGES.items()))
        (root / "organelle.tsv").write_text("".join(f"{k}\t{v}\n" for k, v in SUBJECTS.items()))
        (root / "tiara.txt").write_text("sequence_id\tclass_fst_stage\tclass_snd_stage\n" + "".join(
            f"{c}\t{a}\t{b}\n" for c, (a, b) in self.tiara.items()))
        cols = ["bin", "tier", "alga_call", "lineage", "nuclear_depth"]
        with open(root / "summary.tsv", "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for b in self.bins:
                fh.write("\t".join(str(b[c]) for c in cols) + "\n")
        out = out or root / "out"
        argv = ["organelles", "--seqs", str(seqs), "--out", str(out), "--bins-summary", str(root / "summary.tsv"),
                "--diamond", str(root / "diamond.tsv"), "--lineages", str(root / "lineages.tsv"),
                "--tiara", str(root / "tiara.txt"), *extra]
        if subjects:
            argv += ["--organelle-subjects", str(root / "organelle.tsv")]
        assert main(argv) == 0
        with open(out / "organelles.tsv", newline="") as fh:
            files = {r["file"]: r for r in csv.DictReader(fh, delimiter="\t")}
        with open(out / "paired.tsv", newline="") as fh:
            paired = {r["bin"]: r for r in csv.DictReader(fh, delimiter="\t")}
        return {"files": files, "paired": paired, "out": out}


def test_two_algae_each_gets_its_own_organelles(tmp_path):
    s = (Sample()
         .nuclear("bin.1", CHLAMY_BIN, 30.0).nuclear("bin.2", OSTREO_BIN, 20.0)
         .seq("ns1circ0001", "cp1", 205_000, 900.0, taxa=["chlamy_cp", "synecho"], circular=True)
         .seq("ns1circ0002", "cp2", 72_000, 400.0, taxa=["ostreo_cp", "synecho"], circular=True)
         .seq("bin.7", "mt1", 15_800, 300.0, taxa=["chlamy_mt", "rickettsia"]))
    r = s.run(tmp_path, "--circular-glob", "ns1circ*")
    f = r["files"]
    assert f["ns1circ0001"]["category"] == "plastid" and f["ns1circ0001"]["paired_bin"] == "bin.1"
    assert f["ns1circ0001"]["pair_basis"] == "lineage agrees to class"
    assert f["ns1circ0002"]["category"] == "plastid" and f["ns1circ0002"]["paired_bin"] == "bin.2"
    # a linear mitochondrion (as in Chlamydomonas), found by its genes, not by being a circle
    assert f["bin.7"]["category"] == "mitochondrion" and f["bin.7"]["kind"] == "fragment"
    assert f["bin.7"]["paired_bin"] == "bin.1"
    p = r["paired"]
    assert p["bin.1"]["paired_plastid_bp"] == "205000" and p["bin.1"]["paired_mitochondrion_bp"] == "15800"
    assert p["bin.1"]["paired_plastid_circular"] == "True"
    assert p["bin.2"]["paired_plastid_bp"] == "72000" and p["bin.2"]["paired_mitochondrion_bp"] == "0"
    assert (r["out"] / "bin.1.paired_plastid.fa").is_file()
    assert (r["out"] / "bin.1.paired_mitochondrion.fa").is_file()


def test_same_class_tie_is_left_unpaired(tmp_path):
    s = (Sample()
         .nuclear("bin.1", CHLAMY_BIN, 30.0).nuclear("bin.2", CHLAMY_BIN, 25.0)
         .seq("ns1circ0001", "cp1", 205_000, 900.0, taxa=["chlamy_cp"], circular=True))
    r = s.run(tmp_path, "--circular-glob", "ns1circ*")
    f = r["files"]["ns1circ0001"]
    assert f["category"] == "plastid" and f["paired_bin"] == ""
    assert f["pair_basis"].startswith("ambiguous: 2 bins")
    assert (r["out"] / "unpaired.plastid.fa").is_file()


def test_conflicting_lineage_never_pairs(tmp_path):
    # a diatom plastid in a sample whose only nuclear bin is a green alga
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
         .seq("ns1circ0001", "cp1", 117_000, 800.0, taxa=["diatom_cp"], circular=True))
    f = s.run(tmp_path, "--circular-glob", "ns1circ*")["files"]["ns1circ0001"]
    assert f["category"] == "plastid" and f["paired_bin"] == ""
    assert f["pair_basis"] == "lineage matches no nuclear bin"


def test_rejected_bins_are_not_candidates(tmp_path):
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0, tier="rejected").nuclear("bin.2", OSTREO_BIN, 30.0)
         .seq("ns1circ0001", "cp1", 205_000, 900.0, taxa=["chlamy_cp"], circular=True))
    f = s.run(tmp_path, "--circular-glob", "ns1circ*")["files"]["ns1circ0001"]
    assert f["paired_bin"] == "" and f["pair_basis"] == "lineage matches no nuclear bin"


def test_cyanobacteria_like_circle_without_lineage_pairs_only_with_lone_alga(tmp_path):
    # no organelle protein list, no Tiara: typed by cyanobacteria-like votes on a circle;
    # no eukaryote votes, so no lineage; the lone algal bin is shallower, so pair and flag
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0).nuclear("bin.2", OSTREO_BIN, 20.0, alga="not_algal")
         .seq("ns1circ0001", "cp1", 150_000, 600.0, taxa=["synecho"], circular=True))
    f = s.run(tmp_path, "--circular-glob", "ns1circ*", subjects=False)["files"]["ns1circ0001"]
    assert f["category"] == "plastid" and f["paired_bin"] == "bin.1"
    assert f["pair_basis"].startswith("only algal bin in the sample")
    assert "bacterial plasmid" in f["flags"]


def test_lone_candidate_deeper_than_organelle_is_not_paired(tmp_path):
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 300.0)
         .seq("ns1circ0001", "cp1", 150_000, 60.0, taxa=["synecho"], circular=True))
    f = s.run(tmp_path, "--circular-glob", "ns1circ*", subjects=False)["files"]["ns1circ0001"]
    assert f["category"] == "plastid" and f["paired_bin"] == ""
    assert "deeper than the organelle" in f["pair_basis"]


def test_untyped_eukaryote_circle_pairs_by_lineage(tmp_path):
    # no organelle list: the plastid's genes hit the alga itself (an NR-style database),
    # so they vote eukaryote. A circle like that is an organelle of unknown type.
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0).nuclear("bin.2", OSTREO_BIN, 20.0)
         .seq("ns1circ0001", "cp1", 205_000, 900.0, taxa=["chlamy_cp"], circular=True))
    r = s.run(tmp_path, "--circular-glob", "ns1circ*", subjects=False)
    f = r["files"]["ns1circ0001"]
    assert f["category"] == "organelle_untyped" and f["paired_bin"] == "bin.1"
    assert r["paired"]["bin.1"]["paired_untyped_bp"] == "205000"
    assert (r["out"] / "bin.1.paired_untyped.fa").is_file()


def test_deep_linear_eukaryote_fragment_is_untyped_organelle_but_shallow_one_is_not(tmp_path):
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
         .seq("bin.8", "x1", 40_000, 400.0, taxa=["chlamy"])       # 13x the nucleus
         .seq("bin.9", "x2", 40_000, 35.0, taxa=["chlamy"]))       # a nuclear fragment
    f = s.run(tmp_path, subjects=False)["files"]
    assert f["bin.8"]["category"] == "organelle_untyped" and f["bin.8"]["paired_bin"] == "bin.1"
    assert f["bin.9"]["category"] == "eukaryote" and f["bin.9"]["paired_bin"] == ""


def test_bacterial_small_bin_is_not_an_organelle(tmp_path):
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
         .seq("bin.5", "b1", 300_000, 900.0, taxa=["ecoli"]))
    f = s.run(tmp_path)["files"]["bin.5"]
    assert f["category"] == "prokaryote" and f["paired_bin"] == ""


def test_host_mitochondrion_is_not_paired_with_the_alga(tmp_path):
    # a coral mitochondrion: organelle-encoded, but its lineage is Metazoa
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
         .seq("ns1circ0001", "mt1", 18_000, 2000.0, taxa=["coral_mt"], circular=True))
    f = s.run(tmp_path, "--circular-glob", "ns1circ*")["files"]["ns1circ0001"]
    assert f["category"] == "mitochondrion" and f["paired_bin"] == ""


def test_no_nuclear_bins(tmp_path):
    s = Sample().seq("ns1circ0001", "cp1", 205_000, 900.0, taxa=["chlamy_cp"], circular=True)
    f = s.run(tmp_path, "--circular-glob", "ns1circ*")["files"]["ns1circ0001"]
    assert f["category"] == "plastid" and f["pair_basis"] == "no nuclear bin in the sample"


def test_organelle_subjects_from_fasta(tmp_path):
    (tmp_path / "cp.faa").write_text(">YP_1.1 rbcL [Chlamydomonas]\nMSPQ\n>YP_2.1 psbA\nMTA\n")
    (tmp_path / "mt.faa").write_text(">YP_9.1 cox1\nMFI\n")
    out = tmp_path / "subjects.tsv"
    assert main(["organelle-subjects", "--plastid", str(tmp_path / "cp.faa"),
                 "--mitochondrion", str(tmp_path / "mt.faa"), "--out", str(out)]) == 0
    assert out.read_text().splitlines() == ["YP_1.1\tplastid", "YP_2.1\tplastid", "YP_9.1\tmitochondrion"]


def test_deep_tiara_only_repeat_is_not_an_organelle(tmp_path):
    # an rDNA-array-like bin: very deep, no protein hits, Tiara says eukarya
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 20.0)
         .seq("bin.6", "rep1", 8_000, 400.0, tiara=("eukarya", "n/a")))
    f = s.run(tmp_path)["files"]["bin.6"]
    assert f["category"] == "eukaryote" and f["paired_bin"] == ""


def test_large_deep_linear_eukaryote_bin_is_not_an_organelle(tmp_path):
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 20.0)
         .seq("bin.6", "x1", 1_500_000, 400.0, taxa=["chlamy"], loci=6))
    f = s.run(tmp_path, subjects=False)["files"]["bin.6"]
    assert f["category"] == "eukaryote" and f["paired_bin"] == "" and "too large" in f["flags"]


def test_circular_glob_may_include_the_suffix(tmp_path):
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
         .seq("ns1circ0001", "cp1", 150_000, 600.0, taxa=["synecho"]))     # no circular=true in the header
    f = s.run(tmp_path, "--circular-glob", "ns1circ*.fa", subjects=False)["files"]["ns1circ0001"]
    assert f["kind"] == "circle" and f["category"] == "plastid"


def test_shallow_lineage_untyped_organelle_is_not_paired(tmp_path):
    LINEAGES["euk_only"] = "d__Eukaryota"
    try:
        s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
             .seq("ns1circ0001", "cp1", 100_000, 600.0, taxa=["euk_only"], circular=True))
        f = s.run(tmp_path, "--circular-glob", "ns1circ*", subjects=False)["files"]["ns1circ0001"]
    finally:
        del LINEAGES["euk_only"]
    assert f["category"] == "organelle_untyped" and f["paired_bin"] == ""
    assert f["pair_basis"] == "organelle lineage too shallow to pair"


def test_host_mitochondrion_with_shallow_lineage_is_not_paired():
    # pairing alone: a mitochondrion whose eukaryote hits stop at k__Metazoa, one green-alga bin
    from euk_qc.organelles import NuclearBin, OrganelleFile, pair_file
    from euk_qc.taxonomy import parse_lineage_string
    f = OrganelleFile("ns1circ0001", [], category="mitochondrion",
                      lineage=parse_lineage_string("d__Eukaryota;k__Metazoa"), depth=2000.0)
    pair_file(f, [NuclearBin("bin.1", "MQ", "alga", parse_lineage_string(CHLAMY_BIN), 30.0)])
    assert f.paired_bin == "" and "0 candidate bins" in f.pair_basis


def test_circle_without_any_evidence_is_still_reported_as_a_circle(tmp_path):
    # no hits, no Tiara (as in the Windows dry run): class unknown, but still a closed circle
    s = Sample().nuclear("bin.1", CHLAMY_BIN, 30.0).seq("ns1circ0001", "c1", 4_570, 200.0)
    f = s.run(tmp_path, "--circular-glob", "ns1circ*")["files"]["ns1circ0001"]
    assert f["kind"] == "circle" and f["circular"] == "True" and f["category"] == "unknown"


def test_diatom_bin_from_run_pairs_its_plastid(tmp_path):
    # F1: the nuclear lineage comes from a real `euk_qc run` of a diatom bin (no kingdom
    # rank in its lineage), not a hand-written one; its plastid circle must pair with it
    from conftest import Scenario
    sc = Scenario("phaeo")
    for i in range(10):
        sc.contig(f"ph_{i}", 200_000, 30.0, taxon="diatom", tiara=("eukarya", "n/a"), markers=8)
    sc.run(tmp_path / "run")
    with open(tmp_path / "run" / "out" / "summary.tsv", newline="", encoding="utf-8") as fh:
        row = next(csv.DictReader(fh, delimiter="\t"))
    assert row["lineage"] == DIATOM_BIN
    s = Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
    s.bins.append({c: row[c] for c in ("bin", "tier", "alga_call", "lineage", "nuclear_depth")})
    s.seq("ns1circ0001", "cp1", 117_000, 800.0, taxa=["diatom_cp"], circular=True)
    f = s.run(tmp_path / "org", "--circular-glob", "ns1circ*")["files"]["ns1circ0001"]
    assert f["category"] == "plastid" and f["paired_bin"] == "phaeo"
    assert f["pair_basis"] == "lineage agrees to class"


def test_solver_circ_name_is_a_circle(tmp_path):
    # F2: opus_onephase marks closed circles with a _circ name token, not circular=true
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
         .seq("ns1x", "ns1x_c0_len150000_circ", 150_000, 600.0, taxa=["synecho"]))
    f = s.run(tmp_path, subjects=False)["files"]["ns1x"]
    assert f["kind"] == "circle" and f["category"] == "plastid"


def test_rerun_removes_stale_organelle_fasta(tmp_path):
    # F4: a second run into the same folder must not keep FASTA files the new run did not write
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
         .seq("ns1circ0001", "cp1", 205_000, 900.0, taxa=["chlamy_cp"], circular=True))
    r = s.run(tmp_path / "a", "--circular-glob", "ns1circ*")
    out = r["out"]
    assert (out / "bin.1.paired_plastid.fa").is_file()
    (out / "unpaired.plastid.fa").write_text(">old\nACGT\n", encoding="utf-8")
    (out / "notes.txt").write_text("mine", encoding="utf-8")
    # the same circle, now with no nuclear bin to pair with, into the same --out
    s2 = Sample().seq("ns1circ0001", "cp1", 205_000, 900.0, taxa=["chlamy_cp"], circular=True)
    s2.run(tmp_path / "b", "--circular-glob", "ns1circ*", out=out)
    assert not (out / "bin.1.paired_plastid.fa").exists()
    assert ">cp1" in (out / "unpaired.plastid.fa").read_text(encoding="utf-8")
    assert (out / "notes.txt").read_text(encoding="utf-8") == "mine"
    s2.run(tmp_path / "c", "--circular-glob", "ns1circ*", "--no-fasta", out=out)
    assert not (out / "unpaired.plastid.fa").exists()
# --------------------------------------------------------------------------- graded tie-break (batch 0)

def test_lone_mq_bin_takes_a_mitochondrion_with_no_lineage(tmp_path):
    # Phaeodactylum control: a 45 kb mitochondrion at ~17x the nucleus, lineage d__Eukaryota only;
    # one MQ diatom bin and three LQ scraps. It was "no organelle lineage and 4 candidate bins".
    s = (Sample().nuclear("bin.0", DIATOM_BIN, 224.0, tier="MQ", alga="algal_lineage_no_plastid")
         .nuclear("bin.2", "d__Eukaryota", 14.0, tier="LQ", alga="not_algal")
         .nuclear("bin.3", "d__Eukaryota", 30.0, tier="LQ", alga="not_algal")
         .nuclear("bin.4", "d__Eukaryota", 99.0, tier="rejected", alga="not_algal")
         .seq("bin.15", "mt1", 45_495, 3886.0, taxa=["euk_mt"], loci=10))
    r = s.run(tmp_path)
    f = r["files"]["bin.15"]
    assert f["category"] == "mitochondrion" and f["paired_bin"] == "bin.0"
    assert f["pair_basis"] == "only MQ bin of 3 in the sample, organelle 17x its depth"
    assert "lower-tier bins not ruled out: bin.2 (LQ), bin.3 (LQ)" in f["flags"]
    assert r["paired"]["bin.0"]["paired_mitochondrion_bp"] == "45495"
    assert (r["out"] / "bin.0.paired_mitochondrion.fa").is_file()


def test_lone_mq_algal_bin_takes_a_plastid_with_no_lineage(tmp_path):
    # Nannochloropsis control: a 115 kb plastid circle, four algal candidates, one MQ
    s = (Sample().nuclear("bin.0", "d__Eukaryota;c__Eustigmatophyceae", 150.0, alga="algal_lineage_no_plastid")
         .nuclear("bin.12", DIATOM_BIN, 20.0, tier="LQ", alga="algal_lineage_no_plastid")
         .nuclear("bin.19", DIATOM_BIN, 12.0, tier="LQ", alga="algal_lineage_no_plastid")
         .seq("bin.87", "cp1", 114_868, 1273.0, taxa=["euk_cp"], loci=10))
    f = s.run(tmp_path)["files"]["bin.87"]
    assert f["category"] == "plastid" and f["paired_bin"] == "bin.0"
    assert f["pair_basis"].startswith("only MQ algal bin of 3 in the sample")


def test_two_mq_bins_and_no_lineage_stay_unpaired(tmp_path):
    s = (Sample().nuclear("bin.0", DIATOM_BIN, 200.0).nuclear("bin.1", CHLAMY_BIN, 80.0)
         .nuclear("bin.2", "d__Eukaryota", 14.0, tier="LQ")
         .seq("bin.15", "mt1", 40_000, 3000.0, taxa=["euk_mt"], loci=10))
    f = s.run(tmp_path)["files"]["bin.15"]
    assert f["category"] == "mitochondrion" and f["paired_bin"] == ""
    assert f["pair_basis"] == "no organelle lineage and 3 candidate bins, 2 of them MQ or better"


def test_lone_mq_bin_without_depth_is_not_paired(tmp_path):
    # with several candidates the tie-break never pairs blind: the organelle must be deeper
    s = (Sample().nuclear("bin.0", DIATOM_BIN, "").nuclear("bin.2", "d__Eukaryota", "", tier="LQ")
         .seq("bin.15", "mt1", 40_000, "", taxa=["euk_mt"], loci=10))
    f = s.run(tmp_path)["files"]["bin.15"]
    assert f["paired_bin"] == "" and f["pair_basis"] == "no organelle lineage and no depth to compare with bin.0"


def test_lone_mq_bin_deeper_than_the_organelle_is_not_paired(tmp_path):
    s = (Sample().nuclear("bin.0", DIATOM_BIN, 500.0).nuclear("bin.2", "d__Eukaryota", 14.0, tier="LQ")
         .seq("bin.15", "mt1", 40_000, 300.0, taxa=["euk_mt"], loci=10))
    f = s.run(tmp_path)["files"]["bin.15"]
    assert f["paired_bin"] == "" and "is deeper than the organelle" in f["pair_basis"]


def test_lineage_tie_goes_to_the_single_mq_bin(tmp_path):
    # Chlamydomonas control: the 15 kb mitochondrion's genes reach the order; the main MQ bin
    # and a 7.5 Mb LQ piece of the same genome both agree to class. It was "ambiguous: 2 bins".
    s = (Sample().nuclear("bin.0", CHLAMY_BIN, 60.0, alga="algal_lineage_no_plastid")
         .nuclear("bin.1", CHLAMY_BIN, 55.0, tier="LQ", alga="algal_lineage_no_plastid")
         .seq("bin.70", "mt1", 15_029, 900.0, taxa=["chlamy_mt"], circular=True))
    f = s.run(tmp_path)["files"]["bin.70"]
    assert f["category"] == "mitochondrion" and f["paired_bin"] == "bin.0"
    assert f["pair_basis"] == "lineage agrees to class; the only MQ bin of 2 that agree"
    assert "bin.1 (LQ)" in f["flags"]


def test_solver_circ_suffix_marks_a_circle(tmp_path):
    # opus_onephase names a closed circle inside a bin <bin>_c<i>_len<n>_circ
    from euk_qc.readers import parse_header
    assert parse_header("ns1bin0127_c0_len38989_circ")[1] is True
    assert parse_header("ns1bin0127_c0_len38989_circ extra=1")[1] is True
    assert parse_header("ns1bin0127_c0_len38989")[1] is False
    assert parse_header("ns1bin0127_c0_len38989_circle")[1] is False


def test_closed_cyanobacterial_chromosome_is_not_a_plastid(tmp_path):
    # a 2.5 Mb circle whose genes vote cyanobacteria (a free-living Synechococcus-like genome)
    # passed the "cyanobacteria-like votes on a circle" fallback and was paired with the lone
    # alga as its plastid; no plastid is that large
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
         .seq("ns1circ0001", "cy1", 2_500_000, 300.0, taxa=["synecho"], loci=40, circular=True))
    r = s.run(tmp_path, "--circular-glob", "ns1circ*")
    f = r["files"]["ns1circ0001"]
    assert f["category"] == "prokaryote" and f["paired_bin"] == ""
    assert "not an organelle" in f["flags"]
    assert r["paired"]["bin.1"]["paired_plastid_bp"] == "0"
    assert not (r["out"] / "bin.1.paired_plastid.fa").exists()


def test_alphaproteobacterial_chromosome_in_pieces_is_not_a_mitochondrion(tmp_path):
    # three deep linear pieces of a 1.2 Mb alphaproteobacterium in one small bin: each piece is
    # small, but together they are larger than any algal mitochondrion
    s = Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
    for i in range(3):
        s.seq("bin.9", f"a{i}", 400_000, 250.0, taxa=["rickettsia"], loci=10)
    r = s.run(tmp_path)
    f = r["files"]["bin.9"]
    assert f["category"] == "prokaryote" and f["paired_bin"] == ""
    assert r["paired"]["bin.1"]["paired_mitochondrion_bp"] == "0"


def test_fallback_plastid_of_plastid_size_is_still_typed(tmp_path):
    # the size cap leaves a real cyanobacteria-like plastid circle alone (as in
    # test_cyanobacteria_like_circle_without_lineage_pairs_only_with_lone_alga), and typing by
    # organelle-encoded proteins is never capped
    s = (Sample().nuclear("bin.1", CHLAMY_BIN, 30.0)
         .seq("ns1circ0001", "cp1", 1_400_000, 600.0, taxa=["synecho"], circular=True)
         .seq("ns1circ0002", "cp2", 1_600_000, 600.0, taxa=["chlamy_cp"], circular=True))
    f = s.run(tmp_path, "--circular-glob", "ns1circ*")["files"]
    assert f["ns1circ0001"]["category"] == "plastid"
    assert f["ns1circ0002"]["category"] == "plastid"
