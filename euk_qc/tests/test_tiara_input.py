"""Tiara is optional and lives in its own old environment (Python 3.7 to 3.9, torch 1.7), so
its file can be absent or empty. That must be said, and must not change the other results."""
import json

import pytest

from conftest import clean_alga
from euk_qc.cli import main

HEADER = "sequence_id\tclass_fst_stage\tclass_snd_stage\n"


def _run(tmp_path, *extra):
    if not (tmp_path / "bins").exists():
        clean_alga().write(tmp_path)
    rc = main(["run", "--bins", str(tmp_path / "bins"), "--out", str(tmp_path / "out"),
               "--diamond", str(tmp_path / "diamond.tsv"), "--lineages", str(tmp_path / "lineages.tsv"),
               "--organelle-subjects", str(tmp_path / "organelle.tsv"),
               "--markers", str(tmp_path / "full_table.tsv"), *extra])
    return rc


def _result(tmp_path):
    return json.loads((tmp_path / "out" / "bin1.qc.json").read_text())


def test_runs_without_tiara(tmp_path, capsys):
    assert _run(tmp_path) == 0
    r = _result(tmp_path)
    assert r["alga_call"] == "alga" and r["tiara_prokaryote_fraction"] is None
    assert "tiara" not in capsys.readouterr().err.lower()


def test_missing_tiara_file_is_a_clean_error(tmp_path, capsys):
    assert _run(tmp_path, "--tiara", str(tmp_path / "absent.txt")) == 2
    err = capsys.readouterr().err
    assert "--tiara" in err and "absent.txt" in err


@pytest.mark.parametrize("text", ["", HEADER, HEADER + "other_assembly_1\teukarya\tn/a\n",
                                  "ModuleNotFoundError: No module named 'torch'\n"])
def test_unusable_tiara_file_warns_and_changes_nothing(tmp_path, capsys, text):
    assert _run(tmp_path) == 0
    without = _result(tmp_path)
    capsys.readouterr()
    (tmp_path / "t.txt").write_text(text)
    assert _run(tmp_path, "--tiara", str(tmp_path / "t.txt")) == 0
    assert "--tiara names none of these contigs" in capsys.readouterr().err
    assert _result(tmp_path) == without


def test_organelles_command_says_the_same(tmp_path, capsys):
    clean_alga().write(tmp_path)
    base = ["organelles", "--seqs", str(tmp_path / "bins"), "--out", str(tmp_path / "org")]
    assert main([*base, "--tiara", str(tmp_path / "absent.txt")]) == 2
    (tmp_path / "t.txt").write_text(HEADER)
    assert main([*base, "--tiara", str(tmp_path / "t.txt")]) == 0
    assert "--tiara names none of these contigs" in capsys.readouterr().err
