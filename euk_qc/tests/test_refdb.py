"""build-db against a local mirror of the NCBI and EukProt files.

The selection and download tests need nothing but Python. The end-to-end test
also needs a DIAMOND binary (on PATH, or in the DIAMOND environment variable);
CI downloads the official Linux and Windows builds, so it runs on both."""

from __future__ import annotations

import gzip
import json
import os
import random
import shutil
import subprocess
from pathlib import Path

import pytest

from euk_qc import refdb
from euk_qc.cli import main

import fake_ncbi

DIAMOND = os.environ.get("DIAMOND") or shutil.which("diamond")


@pytest.fixture(scope="module")
def mirror(tmp_path_factory):
    root = tmp_path_factory.mktemp("mirror")
    srv, url = fake_ncbi.serve(root)
    truth = fake_ncbi.build_mirror(root, url)
    yield {"root": root, "url": url, "truth": truth}
    srv.shutdown()


def _args(mirror, out, *extra):
    url = mirror["url"]
    return ["build-db", "--out", str(out), "--ncbi-base", url,
            "--eukprot-proteins-url", f"{url}/eukprot/proteins.tgz",
            "--eukprot-metadata-url", f"{url}/eukprot/metadata.txt",
            "--eukprot-size", str(mirror["truth"]["eukprot_size"]), "--threads", "2", *extra]


def _plan(out: Path) -> dict:
    lines = (out / "algae_ref.plan.tsv").read_text().splitlines()
    head = lines[0].split("\t")
    return {r["accession"]: r for r in (dict(zip(head, l.split("\t"))) for l in lines[1:])}


def test_plan_picks_one_per_group(mirror, tmp_path):
    assert main(_args(mirror, tmp_path / "db", "--plan-only")) == 0
    plan = _plan(tmp_path / "db")
    assert set(plan) == {
        "GCF_000002595.2",     # Chlamydomonas: algae, one per species
        "GCF_000150955.2",     # Phaeodactylum
        "GCF_000001735.4",     # Arabidopsis; Brassica napus shares Brassicaceae
        "GCF_000001405.40",    # human; .39 is replaced
        "GCF_004143615.1",     # coral reference first (its file is missing: the download falls back)
        "GCF_000146045.2",     # yeast
        "GCF_000005845.2",     # E. coli, its merged taxid resolved; Shigella shares the family
        "GCF_000009725.1",     # Synechocystis under the cyanobacteria rule
        "GCF_900000003.1",     # family-less bacteria grouped by phylum; the complete one wins
    }
    assert plan["GCF_000005845.2"]["taxid"] == "562"
    assert plan["GCF_000005845.2"]["rule"] == "bacteria"
    assert plan["GCF_000009725.1"]["rule"] == "cyanobacteria"
    assert plan["GCF_004143615.1"]["rule"] == "coral_sponge_hosts"
    assert plan["GCF_000001405.40"]["rule"] == "vertebrates"
    assert plan["GCF_000002595.2"]["rule"] == "algae_protists"
    assert not (tmp_path / "db" / "algae_ref.dmnd").exists()
    assert (tmp_path / "db" / "taxdump" / "nodes.dmp").exists()


def test_max_assemblies_spreads_over_rules(mirror, tmp_path):
    assert main(_args(mirror, tmp_path / "db", "--plan-only", "--max-assemblies", "3")) == 0
    rules = [r["rule"] for r in _plan(tmp_path / "db").values()]
    assert len(rules) == 3 and len(set(rules)) == 3


def test_download_resumes_partial_file(mirror, tmp_path):
    src = mirror["root"] / "eukprot" / "proteins.tgz"
    dest = tmp_path / "p.tgz"
    data = src.read_bytes()
    (tmp_path / "p.tgz.part").write_bytes(data[:100])
    refdb.download(f"{mirror['url']}/eukprot/proteins.tgz", dest, expect_size=len(data))
    assert dest.read_bytes() == data
    assert not (tmp_path / "p.tgz.part").exists()


def test_download_rejects_corrupt_gzip(mirror, tmp_path, monkeypatch):
    monkeypatch.setattr(refdb.time, "sleep", lambda s: None)
    bad = mirror["root"] / "bad.faa.gz"
    good = gzip.compress(b">a\nMKV\n" * 1000)
    bad.write_bytes(good[: len(good) // 2])
    with pytest.raises(OSError):
        refdb.download(f"{mirror['url']}/bad.faa.gz", tmp_path / "bad.faa.gz", retries=2, check_gzip=True)
    assert not (tmp_path / "bad.faa.gz").exists()


def test_eukprot_name_candidates():
    row = {"Name_to_Use": "Chlorophyta_sp_XYZ", "Genus_UniEuk": "N/A",
           "Taxonomy_UniEuk": "Eukaryota;Archaeplastida;Chloroplastida;Chlorophyta"}
    assert refdb.eukprot_name_candidates(row)[:3] == ["Chlorophyta", "Chloroplastida", "Archaeplastida"]
    row["Name_to_Use"] = "Bigelowiella_natans_CCMP2755"
    assert refdb.eukprot_name_candidates(row)[:2] == ["Bigelowiella natans", "Bigelowiella"]
    assert refdb.eukprot_skipped({"Taxonomy_UniEuk": "Eukaryota;Opisthokonta;Metazoa;Homo"})
    assert not refdb.eukprot_skipped(row)


CODON = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT", "H": "CAT", "I": "ATT",
         "K": "AAA", "L": "CTG", "M": "ATG", "N": "AAT", "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT",
         "T": "ACT", "V": "GTT", "W": "TGG", "Y": "TAT"}


def _contig(rng, proteins):
    parts = []
    for p in proteins:
        parts.append("".join(rng.choice("ACGT") for _ in range(300)))
        parts.append("".join(CODON[a] for a in p) + "TAA")
    parts.append("".join(rng.choice("ACGT") for _ in range(300)))
    return "".join(parts)


@pytest.mark.skipif(not DIAMOND, reason="needs a diamond binary (PATH or DIAMOND=...)")
def test_build_end_to_end_with_diamond(mirror, tmp_path):
    out = tmp_path / "db"
    truth = mirror["truth"]
    assert main(_args(mirror, out, "--diamond", DIAMOND, "--keep-fasta")) == 0
    dmnd = out / "algae_ref.dmnd"
    assert dmnd.exists()
    build = json.loads((out / "algae_ref.build.json").read_text())
    assert build["self_test"] == "ok"
    assert build["assemblies"] == 9

    # taxon map: assembly taxids, organelle names, EukProt names
    tmap, accs = {}, set()
    with gzip.open(out / "_cache" / "algae_ref.taxonmap.tsv.gz", "rt") as fh:
        next(fh)
        for line in fh:
            acc, accv, taxid, _ = line.rstrip("\n").split("\t")
            assert acc == accv and accv not in tmap       # full ids, unique: no "Duplicate keys"
            accs.add(acc)
            tmap[accv] = int(taxid)
    coral = truth["proteins"]["GCF_013753865.1"]          # the fallback candidate's proteins
    assert all(tmap[k] == 45264 for k in coral)
    assert not any(k in tmap for k in truth["proteins"]["GCF_020379485.1"])   # Brassica not picked
    assert all(tmap[k] == 562 for k in truth["proteins"]["GCF_000005845.2"])
    assert tmap["YP_000000001.1"] == 3055                 # shared plastid protein, once
    assert tmap["YP_000000002.1"] == 227086
    assert tmap["YP_000000003.1"] == 3055                 # organism given by a synonym
    assert tmap["YP_000000004.1"] == 2759                 # unknown organism: kept as Eukaryota
    assert tmap["YP_000000102.1"] == 45264
    assert not any(k.startswith("EP00001") for k in tmap)  # Chlamydomonas already from RefSeq
    assert not any(k.startswith("EP00003") for k in tmap)  # Metazoa left to RefSeq
    assert all(tmap[k] == 227086 for k in truth["eukprot"]["EP00002"])
    assert all(tmap[k] == 3041 for k in truth["eukprot"]["EP00004"])   # genus unknown -> Chlorophyta
    assert all(tmap[k] == 999011 for k in truth["eukprot"]["EP00005"])  # not the cnidarian homonym
    assert not any(k.startswith("EP00970") for k in tmap)  # another organism's proteins: left out
    assert build["eukprot"]["data_sets_used"] == 3
    assert build["eukprot"]["skipped_mislabelled"] == 1
    assert build["eukprot"]["skipped_animal_fungus_plant_or_in_refseq"] == 2
    # viruses from the RefSeq release viral division, not per assembly
    assert "GCF_000859985.2" not in _plan(out)
    assert tmap["YP_000000201.1"] == 10298 and tmap["YP_000000202.1"] == 181082
    assert tmap["YP_000000203.1"] == 10239
    assert "YP_000000101.2" not in tmap and build["duplicate_accessions_skipped"] >= 1
    assert tmap["EP00002_g1.t1"] == tmap["EP00002_g1.t2"] == 227086          # both isoforms kept

    osub = (out / "organelle_subjects.tsv").read_text().splitlines()
    kinds = dict(l.split("\t") for l in osub if not l.startswith("#"))
    assert kinds == {k: v[0] for k, v in truth["organelle"].items()}
    with gzip.open(out / "_cache" / "algae_ref.faa.gz", "rt") as fh:
        assert sum(1 for l in fh if l.startswith(">YP_000000001.1")) == 1

    # the pilot's own DIAMOND command on a diatom contig, read by euk_qc with the same taxdump
    rng = random.Random(3)
    diatom = list(truth["proteins"]["GCF_000150955.2"].values())[:4]
    bigelo = list(truth["eukprot"]["EP00002"].values())[:3]
    bins = tmp_path / "bins"
    bins.mkdir()
    (bins / "b1.fa").write_text(f">c_diatom depth=20\n{_contig(rng, diatom)}\n"
                                f">c_bigelo depth=20\n{_contig(rng, bigelo)}\n")
    hits = tmp_path / "hits.tsv"
    cmd = [DIAMOND, "blastx", "-q", str(bins / "b1.fa"), "-d", str(dmnd), "-o", str(hits), "--threads", "2",
           "--range-culling", "-F", "15", "--top", "10", "--evalue", "1e-5", "--outfmt", "6",
           "qseqid", "sseqid", "pident", "length", "qstart", "qend", "evalue", "bitscore", "staxids"]
    subprocess.run(cmd, check=True, capture_output=True)
    qc = tmp_path / "qc"
    assert main(["run", "--bins", str(bins), "--out", str(qc), "--diamond", str(hits),
                 "--taxdump", str(out / "taxdump"),
                 "--organelle-subjects", str(out / "organelle_subjects.tsv")]) == 0
    rows = {l.split("\t")[0]: l.split("\t") for l in (qc / "b1.contigs.tsv").read_text().splitlines()[1:]}
    assert "p__Bacillariophyta" in rows["c_diatom"][8]
    assert int(rows["c_diatom"][7]) == 4
    assert "g__Bigelowiella" in rows["c_bigelo"][8]

    # a rerun finds the database and does nothing
    assert main(_args(mirror, out, "--diamond", DIAMOND)) == 0


def test_organism_of_handles_brackets_in_names():
    assert refdb.organism_of("XP_1.1 protein [Chlamydomonas reinhardtii]") == "Chlamydomonas reinhardtii"
    assert refdb.organism_of("YP_1.1 ycf1 (chloroplast) [[Candida] glabrata]") == "[Candida] glabrata"
    assert refdb.organism_of("YP_1.1 no organism") is None


def test_download_keeps_a_whole_part_on_416(mirror, tmp_path):
    src = mirror["root"] / "eukprot" / "proteins.tgz"
    data = src.read_bytes()
    (tmp_path / "p.tgz.part").write_bytes(data)        # complete, but never renamed
    refdb.download(f"{mirror['url']}/eukprot/proteins.tgz", tmp_path / "p.tgz", expect_size=len(data))
    assert (tmp_path / "p.tgz").read_bytes() == data


def test_stale_taxdump_md5_is_refetched(mirror, tmp_path):
    cache = tmp_path / "cache"
    cache.mkdir()
    (cache / "taxdump.tar.gz.md5").write_text("0" * 32 + "  taxdump.tar.gz\n")    # from an older day
    refdb.fetch_taxdump(mirror["url"], cache, tmp_path / "out")
    assert (tmp_path / "out" / "taxdump" / "names.dmp").exists()


@pytest.mark.skipif(not DIAMOND, reason="needs a diamond binary (PATH or DIAMOND=...)")
def test_failed_download_stops_before_makedb(mirror, tmp_path, monkeypatch):
    real = refdb.Assembly.protein_url
    monkeypatch.setattr(refdb.Assembly, "protein_url",
                        lambda self, base: real(self, base) + ("x" if self.taxid == 1148 else ""))
    out = tmp_path / "db"
    monkeypatch.setattr(refdb, "missing_tolerated", lambda n, total: False)   # as if many had failed
    assert main(_args(mirror, out, "--diamond", DIAMOND, "--no-eukprot")) == 3
    assert not (out / "algae_ref.dmnd").exists()
    assert main(_args(mirror, out, "--diamond", DIAMOND, "--no-eukprot", "--allow-missing")) == 0
    build = json.loads((out / "algae_ref.build.json").read_text())
    assert build["missing_assemblies"] == ["GCF_000009725.1"] and build["self_test"] == "ok"


@pytest.mark.skipif(not DIAMOND, reason="needs a diamond binary (PATH or DIAMOND=...)")
def test_a_few_missing_assemblies_do_not_block_the_build(mirror, tmp_path, monkeypatch):
    monkeypatch.setattr(refdb.time, "sleep", lambda s: None)
    real = refdb.Assembly.protein_url
    monkeypatch.setattr(refdb.Assembly, "protein_url",
                        lambda self, base: real(self, base) + ("x" if self.taxid == 1148 else ""))
    out = tmp_path / "db"
    assert main(_args(mirror, out, "--diamond", DIAMOND, "--no-eukprot")) == 0
    build = json.loads((out / "algae_ref.build.json").read_text())
    assert build["missing_assemblies"] == ["GCF_000009725.1"] and build["assemblies"] == 8


def test_missing_tolerance_rule():
    assert refdb.missing_tolerated(5, 1913)          # Dan's first real build
    assert refdb.missing_tolerated(10, 100)
    assert not refdb.missing_tolerated(11, 100)
    assert refdb.missing_tolerated(38, 1913) and not refdb.missing_tolerated(39, 1913)


@pytest.mark.skipif(not DIAMOND, reason="needs a diamond binary (PATH or DIAMOND=...)")
def test_rebuild_with_other_inputs_does_not_reuse_old_combine(mirror, tmp_path):
    out = tmp_path / "db"
    assert main(_args(mirror, out, "--diamond", DIAMOND, "--max-assemblies", "2", "--keep-fasta",
                      "--no-eukprot")) == 0
    (out / "algae_ref.dmnd").unlink()
    assert main(_args(mirror, out, "--diamond", DIAMOND)) == 0
    build = json.loads((out / "algae_ref.build.json").read_text())
    assert build["assemblies"] == 9 and build["eukprot"]["data_sets_used"] == 3
