"""host_filter screen -> euk_qc --host-screen, both for real."""

import json
import sys
from pathlib import Path

import pytest
from conftest import rand_seq, write_fasta

from host_filter.cli import main as hf_main

EUK_QC_SRC = Path(__file__).resolve().parents[2] / "euk_qc" / "src"
if EUK_QC_SRC.is_dir() and str(EUK_QC_SRC) not in sys.path:
    sys.path.insert(0, str(EUK_QC_SRC))
euk_qc_cli = pytest.importorskip("euk_qc.cli")


def test_screen_feeds_euk_qc(tmp_path, host_genome, host_fasta):
    alga = rand_seq(60_000, 5)
    bins = tmp_path / "bins"
    bins.mkdir()
    write_fasta(bins / "bin.1.fa", [
        ("alga_1 depth=40", alga[:30_000]),
        ("alga_2 depth=41", alga[30_000:]),
        ("coral_mt depth=900 circular=true", host_genome[50_000:66_000]),
        ("coral_rep depth=6", host_genome[200_000:230_000]),
    ])
    hsk = tmp_path / "acropora.hsk"
    assert hf_main(["build", "--fasta", str(host_fasta), "--name", "acropora", "--out", str(hsk),
                    "--scaled", "20"]) == 0
    screen = tmp_path / "host_screen.tsv"
    assert hf_main(["screen", "--contigs", str(bins), "--sketch", str(hsk), "--out", str(screen)]) == 0
    tiara = tmp_path / "tiara.txt"
    tiara.write_text("sequence_id\tclass_fst_stage\tclass_snd_stage\n"
                     "alga_1\teukarya\tn/a\nalga_2\teukarya\tn/a\n"
                     "coral_mt\torganelle\tmitochondrion\ncoral_rep\teukarya\tn/a\n")
    out = tmp_path / "qc"
    assert euk_qc_cli.main(["run", "--bins", str(bins), "--out", str(out), "--tiara", str(tiara),
                            "--host-screen", str(screen)]) == 0
    s = json.loads((out / "bin.1.qc.json").read_text())
    cats = {l.split("\t")[0]: l.split("\t")[4] for l in (out / "bin.1.contigs.tsv").read_text().splitlines()[1:]}
    assert cats == {"alga_1": "eukaryote", "alga_2": "eukaryote", "coral_mt": "host", "coral_rep": "host"}
    assert s["removed_host_kmer_bp"] == 46_000 and s["mitochondrion_bp"] == 0
    assert "coral_rep" not in (out / "bin.1.nuclear.fa").read_text()
