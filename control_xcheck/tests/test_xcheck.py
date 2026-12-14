from __future__ import annotations

import csv
import io
import random
import tarfile
from pathlib import Path

import pytest

from control_xcheck import cli, parsers, pipeline, tools


def tsv(path: Path) -> list[dict]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# --------------------------------------------------------------------------- parsers, on the real formats

COMPLEASM_SUMMARY = """# compleasm version is: 0.2.10
# The lineage dataset is: eukaryota_odb12.2 (Creation date: 2025-01-01, number of genomes: 1, number of BUSCOs: 129)
## lineage: eukaryota_odb12.2
S:93.02%, 120
D:3.10%, 4
F:0.78%, 1
I:0.00%, 0
M:3.10%, 4
N:129
## lineage: stramenopiles_odb12.2
S:80.00%, 80
D:5.00%, 5
R:1.00%, 1
F:4.00%, 4
I:0.00%, 0
M:10.00%, 10
N:100
"""


def test_compleasm_summary(tmp_path):
    p = tmp_path / "summary.txt"
    p.write_text(COMPLEASM_SUMMARY)
    s = parsers.read_compleasm_summary(p)
    assert s["eukaryota_odb12.2"]["complete"] == pytest.approx(96.12)
    assert s["eukaryota_odb12.2"]["N"] == 129
    assert s["stramenopiles_odb12.2"]["complete"] == pytest.approx(86.0)    # S + D + R
    assert s["stramenopiles_odb12.2"]["duplicated"] == pytest.approx(6.0)
    assert parsers.lineage_key(s, "stramenopiles") == "stramenopiles_odb12.2"
    assert parsers.lineage_key(s, "chlorophyta") is None


def test_eukcc_and_tiara_and_skani(tmp_path):
    e = tmp_path / "eukcc.tsv"
    e.write_text("fasta\tcompleteness\tcontamination\tncbi_lng\tncbi_lng_names\nbin.fa\t91.3\t0.5\t1-2759\troot-Eukaryota\n")
    assert parsers.read_eukcc(e) == {"completeness": 91.3, "contamination": 0.5, "lineage": "root-Eukaryota"}
    e.write_text("fasta\tcompleteness\tcontamination\tncbi_lng\tncbi_lng_names\nbin.fa\tNA\tNA\tNA\tNA\n")
    assert parsers.read_eukcc(e)["completeness"] is None

    t = tmp_path / "tiara.txt"
    t.write_text("sequence_id\tclass_fst_stage\tclass_snd_stage\na desc\teukarya\tn/a\nb\tbacteria\tn/a\n"
                 "c\torganelle\tplastid\n")
    r = parsers.read_tiara(t, {"a": 6000, "b": 2000, "c": 1000, "short": 1000})
    assert r["tiara_eukarya_pct"] == 60 and r["tiara_prokarya_pct"] == 20
    assert r["tiara_organelle_pct"] == 10 and r["tiara_too_short_pct"] == 10 and r["tiara_plastid_bp"] == 1000

    k = tmp_path / "skani.tsv"
    k.write_text("Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name\n"
                 "r.fna\tq.fa\t99.12\t87.5\t96.1\tref\tq\n")
    assert parsers.read_skani(k) == [{"ref": "r.fna", "query": "q.fa", "ani": 99.12, "af_ref": 87.5, "af_query": 96.1}]


def test_pick_assembly_prefers_reference_then_level():
    reps = [{"accession": "GCA_1", "assembly_info": {"assembly_level": "Scaffold"}, "assembly_stats": {"contig_n50": 9e6}},
            {"accession": "GCA_2", "assembly_info": {"assembly_level": "Chromosome"}, "assembly_stats": {"contig_n50": 1}},
            {"accession": "GCF_3", "assembly_info": {"assembly_level": "Contig"}, "assembly_stats": {"contig_n50": 1}}]
    assert tools.pick_assembly(reps)["accession"] == "GCF_3"     # RefSeq first
    reps[0]["assembly_info"]["refseq_category"] = "reference genome"
    assert tools.pick_assembly(reps)["accession"] == "GCA_1"


def test_independent_tier():
    assert pipeline.independent_tier(95, 1) == "HQ"
    assert pipeline.independent_tier(95, 6) == "MQ"
    assert pipeline.independent_tier(40, 1) == "LQ"
    assert pipeline.independent_tier(None, 1) == ""


# --------------------------------------------------------------------------- whole runs with stand-in tools

def test_references_only(fakebin, tmp_path, capsys):
    out = tmp_path / "out"
    assert cli.main(["run", "--out", str(out)]) == 0
    refs = tsv(out / "xcheck_refs.tsv")
    assert [r["job"] for r in refs] == ["SRR37784535", "ERR13834996", "ERR13834996", "SRR7526649"]
    # the N. gaditana chromosome-level assembly wins over the scaffold one
    assert refs[1]["accession"] == "GCA_000569095.1"
    assert refs[0]["clade"] == "stramenopiles" and refs[0]["clade_C"] == "85.0"
    assert refs[3]["clade"] == "chlorophyta"
    assert refs[0]["eukcc_completeness"] == "88.5" and refs[0]["tiara_eukarya_pct"] == "100.0"
    assert "Published reference genomes" in (out / "xcheck_report.md").read_text()
    # repeatable: a second run reuses every result
    assert cli.main(["run", "--out", str(out)]) == 0


def test_spiked_self_test(fakebin, tmp_path):
    out = tmp_path / "out"
    assert cli.main(["run", "--out", str(out), "--jobs", "SRR37784535", "--spike", "5"]) == 0
    rows = tsv(out / "xcheck_bins.tsv")
    assert len(rows) == 1 and rows[0]["target"] == "yes"
    assert float(rows[0]["tiara_prokarya_pct"]) == pytest.approx(5, abs=1.5)
    assert rows[0]["species_call"] == "same_species"


def _results(root: Path, job: str, acc: str, qc_completeness: str, tier: str = "MQ",
             before: str = "", rrna: str = "18S") -> None:
    """A pilot results folder as the PC archives it: bins/kept_bins and qc/euk_qc/summary.tsv."""
    kept = root / job / "bins" / "kept_bins"
    kept.mkdir(parents=True)
    rnd = random.Random(acc)
    seqs = [(f"{acc}_c{i}", "".join(rnd.choice("ACGT") for _ in range(60000))) for i in range(3)]
    (kept / "bin.1.fa").write_text("".join(f">{n}\n{s}\n" for n, s in seqs))
    (kept / "bin.2.fa").write_text(">other_c0\n" + "ACGT" * 50000 + "\n")
    (kept / "bin.3.fa").write_text(">tiny\nACGT\n")
    qc = root / job / "qc" / "euk_qc"
    qc.mkdir(parents=True)
    (qc / "summary.tsv").write_text(
        "bin\ttier\tcompleteness\tduplication\tduplication_effective\tcompleteness_before\tduplication_before\t"
        "input_bp\tnuclear_bp\tremoved_prokaryote_bp\tnuclear_rrna\talga_call\tlineage\n"
        f"bin.1\t{tier}\t{qc_completeness}\t2\t1\t{before}\t\t180000\t175000\t0\t{rrna}\talga\td__Eukaryota\n"
        "bin.2\trejected\t0\t0\t0\t\t\t200000\t0\t0\t\tnot_algal\t\n"
        "bin.3\tLQ\t1\t0\t0\t\t\t4\t4\t0\t\tundetermined\t\n")


def test_pack_then_run_agrees(fakebin, tmp_path):
    res = tmp_path / "results"
    _results(res, "SRR37784535", "GCF_000150955.2", "84")
    tar = tmp_path / "bins.tar.gz"
    assert cli.main(["pack", "--results", str(res), "--out", str(tar), "--min-mb", "0.1"]) == 0
    with tarfile.open(tar) as tf:
        names = sorted(tf.getnames())
    # the rejected bin and the one under 0.1 Mb are left out
    assert names == ["SRR37784535/bins/bin.1.fa", "SRR37784535/euk_qc_summary.tsv"]

    out = tmp_path / "out"
    assert cli.main(["run", "--out", str(out), "--bins", str(tar), "--jobs", "SRR37784535"]) == 0
    checks = {c["check"]: c for c in tsv(out / "xcheck_checks.tsv")}
    assert checks["species (skani vs published genome)"]["result"] == "AGREE"
    assert checks["completeness (stramenopiles_odb12.2)"]["result"] == "AGREE"
    assert checks["contamination (EukCC)"]["result"] == "AGREE"
    assert checks["tier"]["result"] == "AGREE"            # 85 / 1.2 -> MQ, as euk_qc said
    assert "No disagreement" in (out / "xcheck_report.md").read_text()


def test_disagreement_fails(fakebin, tmp_path):
    res = tmp_path / "results"
    _results(res, "SRR37784535", "GCF_000150955.2", "40")     # euk_qc says 40%, compleasm 85%
    tar = tmp_path / "bins.tar.gz"
    cli.main(["pack", "--results", str(res), "--out", str(tar), "--min-mb", "0.1"])
    out = tmp_path / "out"
    assert cli.main(["run", "--out", str(out), "--bins", str(tar), "--jobs", "SRR37784535"]) == 1
    md = (out / "xcheck_report.md").read_text()
    assert "disagreement" in md and "completeness (stramenopiles_odb12.2)" in md


def test_unsafe_archive_refused(tmp_path):
    tar = tmp_path / "bad.tar.gz"
    with tarfile.open(tar, "w:gz") as tf:
        data = b">x\nACGT\n"
        ti = tarfile.TarInfo("../evil.fa")
        ti.size = len(data)
        tf.addfile(ti, io.BytesIO(data))
    with pytest.raises(SystemExit):
        cli._safe_extract(tar, tmp_path / "x")


def _run(tmp_path, *results, args=()):
    res = tmp_path / "results"
    for r in results:
        _results(res, *r[:3], **(r[3] if len(r) > 3 else {}))
    tar = tmp_path / "bins.tar.gz"
    cli.main(["pack", "--results", str(res), "--out", str(tar), "--min-mb", "0.1"])
    out = tmp_path / "out"
    rc = cli.main(["run", "--out", str(out), "--bins", str(tar), *args])
    return rc, out


def test_compleasm_lineages_kept_separately(fakebin, tmp_path):
    rc, out = _run(tmp_path, ("SRR37784535", "GCF_000150955.2", "84"), args=("--jobs", "SRR37784535"))
    row = tsv(out / "xcheck_bins.tsv")[0]
    assert row["compleasm_eukaryota"] == "85.0" and row["compleasm_stramenopiles"] == "85.0"


def test_compares_before_cleaning(fakebin, tmp_path):
    # after cleaning 40 (would disagree), before cleaning 83: compared like with like
    rc, out = _run(tmp_path, ("SRR37784535", "GCF_000150955.2", "40", {"before": "83"}),
                   args=("--jobs", "SRR37784535"))
    c = {c["check"]: c for c in tsv(out / "xcheck_checks.tsv")}["completeness (stramenopiles_odb12.2)"]
    assert c["result"] == "AGREE" and c["euk_qc"] == "83.0"


def test_mq_for_missing_rrna_is_not_a_disagreement(fakebin, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_COMPLEASM", "95")
    rc, out = _run(tmp_path, ("SRR37784535", "GCF_000150955.2", "94", {"rrna": ""}),
                   args=("--jobs", "SRR37784535"))
    tier = {c["check"]: c for c in tsv(out / "xcheck_checks.tsv")}["tier"]
    assert (tier["euk_qc"], tier["independent"], tier["result"]) == ("MQ", "HQ", "AGREE")
    assert rc == 0


def test_missing_control_fails(fakebin, tmp_path):
    rc, out = _run(tmp_path, ("SRR37784535", "GCF_000150955.2", "84"),
                   args=("--jobs", "SRR37784535", "SRR7526649"))
    assert rc == 1
    md = (out / "xcheck_report.md").read_text()
    assert "SRR7526649" in md and "control's alga recovered" in md


def test_wrong_alga_fails(fakebin, tmp_path):
    # the Chlamydomonas job's bins are Phaeodactylum: no bin matches the expected genome
    rc, out = _run(tmp_path, ("SRR7526649", "GCF_000150955.2", "84"), args=("--jobs", "SRR7526649"))
    assert rc == 1
    assert any(c["check"] == "control's alga recovered" and c["result"] == "DISAGREE"
               for c in tsv(out / "xcheck_checks.tsv"))


def test_verdict_only_counts_each_jobs_own_target():
    # job A's target is bin.1; job B also has a bin.1. A disagreement on B's non-target must not count.
    checks = [{"job": "B", "bin": "bin.1", "check": "x", "euk_qc": 1, "independent": 50,
               "result": "DISAGREE", "note": ""}]
    assert "No disagreement" in pipeline.report_md([], [], checks, {"A": "bin.1", "B": "bin.3"})


def test_pack_sizes_gzipped_bins_by_sequence(tmp_path):
    import gzip
    kept = tmp_path / "res" / "SRR37784535" / "bins" / "kept_bins"
    kept.mkdir(parents=True)
    with gzip.open(kept / "bin.7.fa.gz", "wt") as fh:
        fh.write(">a\n" + "A" * 200_000 + "\n")      # a few hundred bytes on disk
    tar = tmp_path / "b.tar.gz"
    assert cli.main(["pack", "--results", str(tmp_path / "res"), "--out", str(tar), "--min-mb", "0.1"]) == 0


def test_runs_without_eukcc_database(fakebin, tmp_path, monkeypatch):
    monkeypatch.delenv("EUKCC2_DB")
    out = tmp_path / "out"
    assert cli.main(["run", "--out", str(out), "--jobs", "SRR37784535", "--spike", "5"]) == 0
    row = tsv(out / "xcheck_bins.tsv")[0]
    assert row["eukcc_completeness"] == "" and row["compleasm_stramenopiles"] == "85.0"
    assert "EukCC was not run" in (out / "xcheck_report.md").read_text()
