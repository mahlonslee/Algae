"""Red algae: the check warns when no red algal BUSCO set is configured, and euk_qc's
marker_set_mismatch flag reaches needs_review in pilot_bins.tsv."""

from test_results import by, make_report, qc, setup, write_qc
from test_runner import make


def _set(root, name, kept=False):
    lin = root / "busco" / name
    (lin / "hmms").mkdir(parents=True)
    (lin / "hmms" / "m0.hmm").write_text("NAME  m0\n//\n")
    (lin / "scores_cutoff").write_text("m0 50\n")
    if kept:
        (lin / "bacteria_blind.txt").write_text("m0\n")
    return lin


def _notes(tmp, *sets):
    from pilot_runner.cli import _check_markers

    (tmp / "bm-scg.exe").write_text("")
    cmd = ["{python}", "-m", "euk_qc", "scan-markers", "--bins", "{bins_dir}", "--out", "{out}",
           "--lineage", *map(str, sets), "--threads", "{threads}"]
    cfg = make(tmp, commands__markers=cmd, env={"BM_BM_SCG_M4": str(tmp / "bm-scg.exe")})
    notes, problems = [], []
    _check_markers(cfg, notes, problems)
    assert problems == []
    return notes


def test_check_warns_without_a_red_algal_set(tmp):
    green, stram = _set(tmp, "chlorophyta_odb12.2"), _set(tmp, "stramenopiles_odb12.2")
    assert any("no rhodophyta_odb12.2 set" in n for n in _notes(tmp, green, stram))


def test_check_is_quiet_with_the_red_set_given_as_folder_or_hmms(tmp):
    green, red = _set(tmp, "chlorophyta_odb12.2"), _set(tmp, "rhodophyta_odb12.2")
    notes = _notes(tmp, green, red)
    assert not any("no rhodophyta" in n for n in notes)
    assert "marker set rhodophyta_odb12.2: 1 profiles" in notes
    assert not any("no rhodophyta" in n for n in _notes(tmp, green, red / "hmms"))


def test_check_warns_when_kept_lists_differ(tmp):
    green, red = _set(tmp, "chlorophyta_odb12.2", kept=True), _set(tmp, "rhodophyta_odb12.2")
    assert any("only chlorophyta_odb12.2 of the marker sets have a bacteria_blind.txt" in n
               for n in _notes(tmp, green, red))
    red_kept = _set(tmp / "k", "rhodophyta_odb12.2", kept=True)
    assert not any("kept list;" in n for n in _notes(tmp, green, red_kept))


def test_marker_set_mismatch_needs_review(tmp):
    cfg, store = setup(tmp)
    write_qc(cfg.results_dir / "SRR0000001" / "qc" / "euk_qc" / "summary.tsv",
             [qc("bin.1", "LQ", 48.6, 2.2, flags="marker_set_mismatch: the bin is Rhodophyta but was graded "
                 "on stramenopiles_odb12.2, so completeness reads low; grade it with rhodophyta_odb12")])
    _, rep = make_report(cfg, store)
    b = by(rep["bins"], job="SRR0000001", bin="bin.1")
    assert "marker_set_mismatch" in b["needs_review"]


# ------------------------------------------------- pc_runbook\helpers\add_marker_set.py

import importlib.util  # noqa: E402
import tomllib  # noqa: E402
from pathlib import Path  # noqa: E402

import pytest  # noqa: E402

HELPER = Path(__file__).resolve().parents[2] / "pc_runbook" / "helpers" / "add_marker_set.py"
RED_SET = "D:\\Algae_Data\\busco\\x_rhodophyta\\rhodophyta_odb12.2"


def _helper():
    spec = importlib.util.spec_from_file_location("add_marker_set", HELPER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.skipif(not HELPER.is_file(), reason="pc_runbook is not next to pilot_runner")
@pytest.mark.parametrize("toml", ["pilot_runner/pilot.toml", "pc_runbook/pilot.pc.toml"])
def test_add_marker_set_on_the_real_configs(tmp, toml):
    src = Path(__file__).resolve().parents[2] / toml
    if not src.is_file():
        pytest.skip(f"{toml} not here")
    h = _helper()
    p = tmp / "pilot.toml"
    p.write_bytes(src.read_bytes())
    before = tomllib.loads(p.read_text(encoding="utf-8"))
    assert h.main(["x", str(p), RED_SET]) == 0
    after = tomllib.loads(p.read_text(encoding="utf-8"))
    sets = after["commands"]["markers"][after["commands"]["markers"].index("--lineage") + 1:]
    assert sets.count(RED_SET) == 1 and sets[-1] == RED_SET
    # nothing else changed
    after["commands"]["markers"] = [x for x in after["commands"]["markers"] if x != RED_SET]
    before["commands"]["markers"] = [x for x in before["commands"]["markers"] if x != RED_SET]
    assert after == before
    first = p.read_text(encoding="utf-8")
    assert h.main(["x", str(p), RED_SET.replace("\\", "/") + "/"]) == 0     # already there, any spelling
    assert p.read_text(encoding="utf-8") == first
    assert len(list(tmp.glob("pilot.toml.*.bak"))) <= 1


@pytest.mark.skipif(not HELPER.is_file(), reason="pc_runbook is not next to pilot_runner")
def test_add_marker_set_refuses_what_it_cannot_do_safely(tmp):
    h = _helper()
    p = tmp / "pilot.toml"
    odd = ('[commands]\nmarkers = ["{python}", "-m", "euk_qc", "scan-markers", "--lineage", \'D:\\a\', '
           '"--threads", "4"]   # a comment ] with a bracket\n[qc]\nx = 1\n')
    p.write_text(odd, encoding="utf-8")
    assert h.main(["x", str(p), RED_SET]) == 1 and p.read_text(encoding="utf-8") == odd
    ok = ('[commands]\nmarkers = ["{python}", "-m", "euk_qc", "scan-markers",\n'
          '           "--lineage", \'D:\\a\',   # trailing comma and a comment ]\n]\n[qc]\nx = 1\n')
    p.write_text(ok, encoding="utf-8")
    assert h.main(["x", str(p), RED_SET]) == 0
    got = tomllib.loads(p.read_text(encoding="utf-8"))
    assert got["commands"]["markers"][-2:] == ["D:\\a", RED_SET] and got["qc"]["x"] == 1
    p.write_text('[commands]\nmarkers = ["bm-scg"]\n', encoding="utf-8")
    assert h.main(["x", str(p), RED_SET]) == 1
