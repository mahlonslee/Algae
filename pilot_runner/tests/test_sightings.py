"""The sightings log: out-of-scope finds written down from outputs a job already has."""

import csv
import gzip
import json
from pathlib import Path

from pilot_runner.jobs import Job, Run
from pilot_runner.sightings import SIGHTING_COLUMNS, collect, path_depths, write_all, write_job


def _tsv(path: Path, rows: list[dict]):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def _job_folder(tmp: Path) -> tuple[Path, Path, Path]:
    bins, qc, shards = tmp / "bins", tmp / "qc", tmp / "bins" / "unbinned_shards"
    shards.mkdir(parents=True)
    (shards / "ns1bin0007.fa").write_text(">ns1bin0007_c0_len12\nACGTACGTACGT\n")
    (shards / "ns1bin0008.fa").write_text(">ns1bin0008_c0_len4\nACGT\n")
    man = {
        "bins": {
            "ns1bin0001": {"bp": 13_000_000, "n50": 900_000, "n_contigs": 40},       # in-scope alga
            "ns1bin0002": {"bp": 3_000_000, "n50": 20_000, "n_contigs": 400},        # fungus
            "ns1bin0003": {"bp": 197_000_000, "n50": 500_000, "n_contigs": 900,      # at its ceiling
                           "size_ceiling": {"ceiling_mb": 200, "euk_present": 60, "euk_dup_frac": 0.12,
                                            "euk_confirmed": True}},
        },
        "parked_shards": {
            "ns1bin0007": {"bp": 2_500_000, "n50": 3000, "n_contigs": 900, "n_circular": 0,
                           "reason": "shatter_gate", "may_hold_two_eukaryotes": {"present": 40, "duplication": 20}},
            "ns1bin0008": {"bp": 400_000, "n_contigs": 50, "reason": "shatter_gate"},   # under min_shard_mb
        },
    }
    (bins / "unified_manifest.json").write_text(json.dumps(man))
    # depth 4 over 3 kb, depth 30 over 1 kb: length-weighted median 4
    (bins / "parked.paths.tsv").write_text("ns1bin0007_c0_len3000\t11+:3000:4.0:*,12-:1000:30.0:S\n")
    (bins / "contigs.paths.tsv").write_text("ns1bin0003_c0_len5\t1+:5000:12.5:*\n")
    base = {"tier": "", "alga_call": "", "lineage": "", "completeness": "", "duplication": "", "host_veto": "",
            "input_bp": "", "nuclear_bp": "", "nuclear_contigs": "", "eukaryote_fraction": "",
            "nuclear_depth": "", "flags": "", "reasons": ""}
    _tsv(qc / "euk_qc" / "summary.tsv", [
        {**base, "bin": "ns1bin0001", "tier": "HQ", "alga_call": "alga", "completeness": "97",
         "nuclear_bp": "13000000", "eukaryote_fraction": "0.99", "nuclear_depth": "40"},
        {**base, "bin": "ns1bin0002", "tier": "MQ", "alga_call": "not_algal", "lineage": "Fungi;Ascomycota",
         "completeness": "50", "nuclear_bp": "3000000", "eukaryote_fraction": "0.95", "nuclear_depth": "5"},
        {**base, "bin": "ns1bin0004", "tier": "LQ", "alga_call": "alga", "completeness": "20",
         "nuclear_bp": "6000000", "eukaryote_fraction": "0.9", "nuclear_depth": "2"},
    ])
    obase = {"kind": "circle", "bp": "", "contigs": "1", "circular": "True", "depth": "", "lineage": "",
             "paired_bin": "", "flags": ""}
    _tsv(qc / "organelles" / "organelles.tsv", [
        {**obase, "file": "ns1circ0001.fa", "category": "plastid", "bp": "120000", "depth": "60",
         "lineage": "Dinophyceae", "paired_bin": ""},
        {**obase, "file": "ns1circ0002.fa", "category": "plastid", "bp": "100000", "paired_bin": "ns1bin0001"},
        {**obase, "file": "ns1bin0099.fa", "category": "mitochondrion", "bp": "3000"},         # too small
    ])
    return bins, qc, shards


def _job():
    return Job("SRR0000001", [Run("SRR0000001", gbp_total=8.0, cap_gbp=10.0)])


def test_path_depths_weighted_median(tmp_path):
    bins, _, _ = _job_folder(tmp_path)
    assert path_depths(bins / "parked.paths.tsv") == {"ns1bin0007": 4.0}
    assert path_depths(tmp_path / "missing.tsv") == {}


def test_collect_finds_every_kind(tmp_path):
    bins, qc, _ = _job_folder(tmp_path)
    rows, fasta = collect(_job(), bins, qc)
    by = {(r["sighting"], r["name"]): r for r in rows}
    assert set(by) == {("parked_shard", "ns1bin0007"), ("qc_bin", "ns1bin0002"), ("qc_bin", "ns1bin0004"),
                       ("orphan_organelle", "ns1circ0001.fa"), ("at_ceiling", "ns1bin0003")}
    shard = by[("parked_shard", "ns1bin0007")]
    assert shard["depth"] == 4.0 and shard["reason"] == "shatter_gate" and "may_hold_two" in shard["flags"]
    assert shard["sample_gbp"] == 8.0 and shard["gbp_for_20x"] == 40.0     # 8 Gbp gave 4x, 20x needs 40
    assert by[("qc_bin", "ns1bin0002")]["category"] == "non_algal_eukaryote"
    lq = by[("qc_bin", "ns1bin0004")]
    assert lq["category"] == "alga_incomplete" and lq["est_genome_mb"] == 30.0
    assert by[("orphan_organelle", "ns1circ0001.fa")]["lineage"] == "Dinophyceae"
    assert by[("at_ceiling", "ns1bin0003")]["depth"] == 12.5
    assert [b for b, _ in fasta] == ["ns1bin0007"]


def test_write_job_and_gather(tmp_path):
    bins, qc, _ = _job_folder(tmp_path / "results" / "SRR0000001")
    out = tmp_path / "results" / "SRR0000001" / "sightings"
    assert write_job(_job(), bins, qc, out) == 5
    with gzip.open(out / "sightings.fa.gz", "rt") as fh:
        assert fh.read().startswith(">ns1bin0007_c0")
    rows = list(csv.DictReader(open(out / "sightings.tsv"), delimiter="\t"))
    assert list(rows[0]) == SIGHTING_COLUMNS
    assert {r["fasta"] for r in rows if r["sighting"] == "parked_shard"} == {"sightings/sightings.fa.gz"}
    path = write_all(tmp_path / "results", [_job(), Job("SRR0000002", [])], tmp_path / "report")
    assert len(list(csv.DictReader(open(path), delimiter="\t"))) == 5


def test_fasta_cap_and_off_switch(tmp_path):
    bins, qc, _ = _job_folder(tmp_path)
    out = tmp_path / "s"
    write_job(_job(), bins, qc, out, {"max_fasta_mb": 0.0})
    rows = list(csv.DictReader(open(out / "sightings.tsv"), delimiter="\t"))
    assert [r["fasta"] for r in rows if r["sighting"] == "parked_shard"] == ["not kept"]
    assert write_job(_job(), bins, qc, tmp_path / "off", {"enabled": False}) is None
    assert not (tmp_path / "off").exists()


def test_never_raises(tmp_path):
    # an unreadable manifest and no QC: nothing to list, and no exception into the runner
    (tmp_path / "bins").mkdir()
    (tmp_path / "bins" / "unified_manifest.json").write_text("{not json")
    assert write_job(_job(), tmp_path / "bins", tmp_path / "qc", tmp_path / "out") == 0

