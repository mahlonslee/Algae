"""The genome-level ANI check (genome_ani): in the place step, the back-fill command, and
the report. ani.tsv files are written with genome_ani's own writer and column list, so a
renamed column there breaks a test here first."""

import argparse
import os
import random
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import base_config
from pilot_runner import cli
from pilot_runner.config import ConfigError, config_from_dict
from pilot_runner.state import StateStore
from test_results import by, make_report, setup
from test_runner import make, network_ok, run, state  # noqa: F401  (fixture)

GENOME_ANI_SRC = Path(__file__).resolve().parents[2] / "genome_ani" / "src"
pytestmark = pytest.mark.skipif(not GENOME_ANI_SRC.is_dir(), reason="genome_ani is not next to pilot_runner")


def _ani_writer():
    sys.path.insert(0, str(GENOME_ANI_SRC))
    try:
        from genome_ani.db import write_tsv
        from genome_ani.search import BIN_COLUMNS
        return write_tsv, BIN_COLUMNS
    finally:
        sys.path.remove(str(GENOME_ANI_SRC))
        for k in [k for k in sys.modules if k.split(".")[0] == "genome_ani"]:
            del sys.modules[k]


WRITE_TSV, ANI_COLUMNS = _ani_writer()


def ani_row(bin, call, ani="", af="", ref="", org="", flags=""):
    return {"bin": bin, "bp": 30_000_000, "windows": 3000, "assessed_windows": 2990, "assessed_bp": 29_900_000,
            "sampled_kmers": 150_000, "call": call, "ani": ani, "af_query": af, "af_ref": af,
            "best_ref": ref, "best_organism": org, "best_group": "Chlorophyta" if ref else "",
            "references_hit": 1 if ref else 0, "flags": flags}


def write_ani(folder: Path, rows):
    folder.mkdir(parents=True, exist_ok=True)
    WRITE_TSV(folder / "ani.tsv", ANI_COLUMNS, rows)


# --------------------------------------------------------------------------- report


def test_report_combines_ani_with_marker_calls(tmp):
    cfg, store = setup(tmp)
    res = cfg.results_dir
    write_ani(res / "SRR0000001" / "ani", [ani_row("bin.1", "known_species", "99.80", "91.0", "GCF_000214015.3",
                                                   "Ostreococcus tauri")])
    # markers say new species, but the genome is in the catalog: a known species
    write_ani(res / "SRR0000002" / "ani", [
        ani_row("bin.1", "known_species", "97.10", "60.5", "GCA_000341545.2", "Galdieria sulphuraria"),
        ani_row("bin.3", "no_close_genome", "", "")])
    write_ani(res / "SRR0000003" / "ani", [ani_row("bin.1", "no_close_genome")])
    # the failed job's result is read from scratch
    write_ani(cfg.work / "SRR0000004" / "place" / "ani", [
        ani_row("bin.1", "new_species", "94.60", "70.0", "GCA_9.1", "Navicula fakeana", flags="ani_near_cutoff")])
    out, rep = make_report(cfg, store)
    bins = rep["bins"]

    b = by(bins, job="SRR0000001", bin="bin.1")
    assert (b["call"], b["ani_call"], b["ani"], b["ani_organism"]) == \
        ("known_species", "known_species", "99.80", "Ostreococcus tauri")
    assert b["novelty_basis"].startswith("genome ANI 99.80% to Ostreococcus tauri") and b["first_genome"] == ""

    g = by(bins, job="SRR0000002", bin="bin.1")
    assert g["novelty"] == "new_species_candidate"          # the marker call is kept
    assert g["call"] == "known_species" and g["novel_candidate"] == ""
    assert "ani_same_species_markers_novel" in g["needs_review"]
    assert "markers: new_species_candidate" in g["novelty_basis"]

    m = by(bins, job="SRR0000002", bin="bin.3")
    assert m["call"] == "new_genus_candidate" and m["novel_candidate"] == "yes"
    assert m["ani_call"] == "no_close_genome" and m["first_genome"] == "yes"

    coral = by(bins, job="SRR0000003", bin="bin.1")
    assert coral["call"] == "host" and coral["first_genome"] == ""

    d = by(bins, job="SRR0000004", bin="bin.1")
    assert d["ani_call"] == "new_species" and d["first_genome"] == "yes"
    assert "ani_near_cutoff" in d["needs_review"]

    s = {r["job"]: r for r in rep["samples"]}
    assert (s["SRR0000002"]["ani_checked"], s["SRR0000002"]["ani_known_species"],
            s["SRR0000002"]["first_genomes"]) == (2, 1, 1)
    assert s["co_pond_set"]["ani_checked"] == ""             # no ANI result: blank, not 0
    roll = rep["rollup"]
    assert roll["ani_checked"] == 5 and len(roll["ani_known"]) == 2
    assert [b["bin"] for b in roll["first_genomes"]] == ["bin.3", "bin.1"]
    calls = {r["genome ANI call"]: r["total"] for r in roll["ani_calls"]}
    assert calls == {"known_species": 2, "new_species": 1, "no_close_genome": 2}   # the coral bin too
    md = (out / "pilot_report.md").read_text(encoding="utf-8")
    assert "against published genomes (ANI)" in md and "no genome of their species" in md
    assert "Galdieria sulphuraria" in (out / "pilot_report.html").read_text(encoding="utf-8")
    with open(out / "pilot_bins.tsv", encoding="utf-8-sig") as fh:
        assert "ani_call" in fh.readline().split("\t")


def test_report_borderline_ani_does_not_overrule_markers(tmp):
    cfg, store = setup(tmp)
    write_ani(cfg.results_dir / "SRR0000002" / "ani", [
        ani_row("bin.1", "known_species", "95.60", "88.0", "GCA_000341545.2", "Galdieria sulphuraria",
                flags="ani_near_cutoff")])
    _, rep = make_report(cfg, store)
    g = by(rep["bins"], job="SRR0000002", bin="bin.1")
    # the candidate is kept, but a genome at the species line is no agreement: not counted
    assert g["call"] == "new_species_candidate" and g["novel_candidate"] == ""
    assert "ani_borderline_same_species" in g["needs_review"] and "ani_near_cutoff" in g["needs_review"]
    assert "novelty_needs_genome_check" in g["needs_review"]


def test_report_novelty_needs_a_genome_check(tmp):
    """[report] novelty_needs_genome (default on): a marker novelty claim counts only when
    genome_ani looked and found no genome of the species. No ANI result, or not_assessed: the
    call stays, flagged novelty_needs_genome_check, and the bin is not a candidate."""
    cfg, store = setup(tmp)
    write_ani(cfg.results_dir / "SRR0000002" / "ani", [
        ani_row("bin.3", "not_assessed", "99.20", "80.0", "GCA_1.1", "X y", flags="low_assessed_fraction")])
    _, rep = make_report(cfg, store)
    m = by(rep["bins"], job="SRR0000002", bin="bin.3")
    assert m["call"] == "new_genus_candidate" and m["novel_candidate"] == ""
    assert "novelty_needs_genome_check" in m["needs_review"]
    assert rep["rollup"]["novel"] == []
    (tmp / "off").mkdir()
    cfg, store = setup(tmp / "off", novelty_needs_genome=False)
    write_ani(cfg.results_dir / "SRR0000002" / "ani", [
        ani_row("bin.3", "not_assessed", "99.20", "80.0", "GCA_1.1", "X y", flags="low_assessed_fraction")])
    _, rep = make_report(cfg, store)
    m = by(rep["bins"], job="SRR0000002", bin="bin.3")
    assert m["novel_candidate"] == "yes" and "novelty_needs_genome_check" not in m["needs_review"]


@pytest.mark.parametrize("needs_genome", [True, False])
def test_report_relative_genome_caps_marker_novelty(tmp, needs_genome):
    """genome_ani new_species (a genome over a quarter of the bin, under 95%: a relative in the same
    genus) contradicts a marker call of a new genus or deeper. The mock v2 case: a known Galdieria
    strain whose own genome is not in the catalog, 88% to another Galdieria, 18S says new order."""
    cfg, store = setup(tmp, novelty_needs_genome=needs_genome)
    write_ani(cfg.results_dir / "SRR0000002" / "ani", [
        ani_row("bin.3", "new_species", "88.42", "30.8", "GCF_000341285.1", "Galdieria sulphuraria")])
    _, rep = make_report(cfg, store)
    m = by(rep["bins"], job="SRR0000002", bin="bin.3")
    assert m["novelty"] == "new_genus_candidate"            # the marker call is kept in its column
    assert m["novel_candidate"] == "yes" and m["first_genome"] == "yes"
    if needs_genome:
        assert m["call"] == "new_species_candidate"
        assert "ani_relative_caps_marker_novelty" in m["needs_review"]
        assert m["novelty_basis"].startswith("capped by genome ANI 88.42% over 30.8% of the bin to Galdieria")
        assert "markers: new_genus_candidate" in m["novelty_basis"]
    else:
        assert m["call"] == "new_genus_candidate"


def test_bad_novelty_needs_genome_setting(tmp):
    raw = base_config(tmp)
    raw["report"] = {"novelty_needs_genome": "yes"}
    with pytest.raises(ConfigError, match="novelty_needs_genome"):
        config_from_dict(raw)


def _skani_row(bin, flag, ani="94.10"):
    return {"bin": bin, "ga_call": "known_species", "ga_ani": "95.40", "ga_af_query": "88.0",
            "ga_best_ref": "GCA_1.1", "skani_call": "below_species_line" if flag == "skani_says_new" else "",
            "skani_ani": ani, "skani_af_query": "85.0", "skani_ref": "GCA_1.1", "flag": flag}


@pytest.mark.parametrize("job,flag", [("SRR0000001", "skani_says_new"), ("SRR0000002", "skani_says_new"),
                                      ("SRR0000002", "skani_agrees"), ("SRR0000002", "skani_unchecked")])
def test_report_skani_check_adds_a_flag_and_changes_no_call(tmp, job, flag):
    """[ani] skani_check: pyskani's second opinion (skani_check.tsv beside ani.tsv) shows as a
    review flag; the bin's call, tier and candidate status are what they are without it."""
    cfg, store = setup(tmp)
    rows = [ani_row("bin.1", "known_species", "95.40", "88.0", "GCA_1.1", "X y", flags="ani_near_cutoff")]
    write_ani(cfg.results_dir / job / "ani", rows)
    _, before = make_report(cfg, store)
    WRITE_TSV(cfg.results_dir / job / "ani" / "skani_check.tsv",
              list(_skani_row("x", "y")), [_skani_row("bin.1", flag), _skani_row("bin.9", "skani_says_new")])
    _, after = make_report(cfg, store)
    b0, b1 = by(before["bins"], job=job, bin="bin.1"), by(after["bins"], job=job, bin="bin.1")
    for k in ("call", "tier", "novel_candidate", "first_genome", "ani_call", "ani"):
        assert b0[k] == b1[k], k
    extra = sorted(set(b1["needs_review"].split("; ")) - set(b0["needs_review"].split("; ")))
    assert extra == ([] if flag == "skani_agrees" else [flag])
    before["rollup"].pop("generated")         # the time of the report, in seconds
    for k, v in before["rollup"].items():     # the same counts; the listed bins differ only in needs_review
        assert (len(v) == len(after["rollup"][k])) if isinstance(v, list) else v == after["rollup"][k], k


@pytest.mark.parametrize("ani,msg", [
    ({"db": "x", "skani_check": True}, "skani_genomes"), ({"skani_check": "yes"}, "skani_check"),
    ({"skani_genomes": 3}, "skani_genomes"),
])
def test_bad_skani_settings(tmp, ani, msg):
    raw = base_config(tmp)
    raw["ani"] = ani
    with pytest.raises(ConfigError, match=msg):
        config_from_dict(raw)


def test_report_partial_match_is_not_a_first_genome(tmp):
    cfg, store = setup(tmp)
    write_ani(cfg.results_dir / "SRR0000002" / "ani", [
        ani_row("bin.3", "no_close_genome", "99.10", "12.0", "GCA_1.1", "X y", flags="partial_match_at_species_level")])
    _, rep = make_report(cfg, store)
    m = by(rep["bins"], job="SRR0000002", bin="bin.3")
    assert m["first_genome"] == "" and "ani_partial_match_at_species_level" in m["needs_review"]


def test_report_not_assessed_bin_needs_review(tmp):
    """A bin mostly in short contigs is not_assessed (flag low_assessed_fraction): no ANI call,
    though its best hit may be at 99%, so someone has to look at it."""
    cfg, store = setup(tmp)
    write_ani(cfg.results_dir / "SRR0000002" / "ani", [
        ani_row("bin.3", "not_assessed", "99.20", "80.0", "GCA_1.1", "X y", flags="low_assessed_fraction")])
    _, rep = make_report(cfg, store)
    m = by(rep["bins"], job="SRR0000002", bin="bin.3")
    assert m["ani_call"] == "not_assessed" and "ani_low_assessed_fraction" in m["needs_review"]


def test_report_ani_new_species_where_markers_say_known(tmp):
    cfg, store = setup(tmp)
    write_ani(cfg.results_dir / "SRR0000001" / "ani", [
        ani_row("bin.1", "new_species", "92.40", "45.0", "GCF_1.1", "Ostreococcus lucimarinus")])
    _, rep = make_report(cfg, store)
    b = by(rep["bins"], job="SRR0000001", bin="bin.1")
    assert b["call"] == "known_species" and "ani_new_species_markers_known" in b["needs_review"]
    assert b["first_genome"] == "yes"


def test_report_without_ani_unchanged(tmp):
    cfg, store = setup(tmp)
    out, rep = make_report(cfg, store)
    assert rep["rollup"]["ani_checked"] == 0
    assert all(b["ani_call"] == "" and b["first_genome"] == "" for b in rep["bins"])
    md = (out / "pilot_report.md").read_text(encoding="utf-8")
    assert "Genome-level check (ANI against published genomes): not run yet" in md


@pytest.mark.parametrize("ani,msg", [
    ({"min_ani": 101}, "min_ani"), ({"min_af": "25"}, "min_af"), ({"tiers": ["XQ"]}, "tiers"),
    ({"tiers": []}, "tiers"), ({"extra_args": "--window 5000"}, "extra_args"),
])
def test_bad_ani_settings(tmp, ani, msg):
    raw = base_config(tmp)
    raw["ani"] = ani
    with pytest.raises(ConfigError, match=msg):
        config_from_dict(raw)


# --------------------------------------------------------------------------- with the real genome_ani


def _seq(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def _mutate(rng, s, d):
    return "".join(rng.choice("ACGT".replace(c, "")) if rng.random() < d else c for c in s)


def _build_db(tmp, ref):
    fa = tmp / "ref.fa"
    fa.write_text(f">chr1\n{ref}\n")
    db = tmp / "ani db"
    env = {**os.environ, "PYTHONPATH": str(GENOME_ANI_SRC)}
    table = tmp / "ref.tsv"
    table.write_text("path\tid\torganism\tgroup\tsource\nref.fa\tGCA_7.1\tChlorella testensis\tChlorophyta\tNCBI\n")
    subprocess.run([sys.executable, "-m", "genome_ani", "add", "--db", str(db), "--fasta", str(fa),
                    "--table", str(table), "--threads", "1"], check=True, env=env, capture_output=True)
    return db


@pytest.fixture
def alga(tmp):
    """A reference genome in a genome_ani database, and the fake solver's bin.1 carrying
    150 kb of it at 99% identity."""
    rng = random.Random(4)
    ref = _seq(rng, 200_000)
    db = _build_db(tmp, ref)
    extra = tmp / "extra.fa"
    q = _mutate(rng, ref[:150_000], 0.01)
    extra.write_text("".join(f">alga_{i} depth=30\n{q[i:i + 15_000]}\n" for i in range(0, len(q), 15_000)))
    return db, extra


def test_place_step_runs_ani_and_archives_it(tmp, alga):
    db, extra = alga
    cfg = make(tmp, paths__genome_ani_src=str(GENOME_ANI_SRC),
               env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_BIN_EXTRA": str(extra)},
               ani={"db": str(db), "tiers": ["HQ"]}, report={"after_each_job": True})
    assert run(cfg, only=["SRR0000001"]) == 0
    facts = state(cfg, "SRR0000001")["stages"]["place"]["facts"]
    assert facts["ani_bins"] == 1 and facts["ani_calls"] == {"known_species": 1}
    arch = cfg.results_dir / "SRR0000001" / "ani"
    rows = (arch / "ani.tsv").read_text().splitlines()
    head = rows[0].split("\t")
    row = dict(zip(head, rows[1].split("\t")))
    assert row["bin"] == "bin.1" and row["call"] == "known_species" and row["best_ref"] == "GCA_7.1"
    # bin.1 is 150 kb of alga plus 8 kb of simple repeats (no sampled k-mers): AF near 100%
    assert abs(float(row["ani"]) - 99.0) < 0.7 and float(row["af_query"]) > 90
    assert (arch / "params.json").is_file() and not (arch / "input").exists()
    rep = (cfg.data / "report" / "pilot_bins.tsv").read_text(encoding="utf-8-sig")
    assert "Chlorella testensis" in rep


def test_place_step_runs_skani_check(tmp):
    """[ani] skani_check on, with the real genome_ani and pyskani: a bin near the species line is
    re-measured and skani_check.tsv is archived beside ani.tsv."""
    pytest.importorskip("pyskani")
    rng = random.Random(9)
    ref = _seq(rng, 400_000)
    db = _build_db(tmp, ref)
    genomes = tmp / "skani genomes"
    genomes.mkdir()
    (genomes / "GCA_7.1.fa").write_text(f">chr1\n{ref}\n")      # an added genome: found by its id, no download
    extra = tmp / "extra.fa"
    q = _mutate(rng, ref[:300_000], 0.045)
    extra.write_text("".join(f">alga_{i} depth=30\n{q[i:i + 15_000]}\n" for i in range(0, len(q), 15_000)))
    over = dict(paths__genome_ani_src=str(GENOME_ANI_SRC),
                env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_BIN_EXTRA": str(extra)})
    cfg = make(tmp, ani={"db": str(db), "tiers": ["HQ"], "skani_check": True, "skani_genomes": str(genomes)},
               **over)
    assert run(cfg, only=["SRR0000001"]) == 0
    facts = state(cfg, "SRR0000001")["stages"]["place"]["facts"]
    arch = cfg.results_dir / "SRR0000001" / "ani"
    ani = (arch / "ani.tsv").read_text()
    assert "ani_near_cutoff" in ani
    sk = (arch / "skani_check.tsv").read_text().splitlines()
    row = dict(zip(sk[0].split("\t"), sk[1].split("\t")))
    assert row["bin"] == "bin.1" and row["skani_ref"] == "GCA_7.1" and 94 < float(row["skani_ani"]) < 97
    assert row["flag"] in ("skani_agrees", "skani_says_new")
    assert facts["skani_flags"] == {row["flag"]: 1}
    assert not list(genomes.glob("*.zip"))                     # nothing downloaded


def test_backfill_command(tmp, alga, capsys):
    db, extra = alga
    over = dict(paths__genome_ani_src=str(GENOME_ANI_SRC),
                env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_BIN_EXTRA": str(extra)})
    cfg = make(tmp, **over)
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    assert not (cfg.results_dir / "SRR0000001" / "ani").exists()
    args = argparse.Namespace(only=None, slice=None, limit=None, no_coassembly=False, redo=False)
    assert cli.cmd_ani(cfg, args) == 2                       # no [ani] db set
    cfg = make(tmp, ani={"db": str(db), "tiers": ["HQ"]}, **over)
    assert cli.cmd_ani(cfg, args) == 0
    out = capsys.readouterr().out
    assert "SRR0000001: 1 bins 1 known_species" in out and "2 jobs checked" in out
    assert (cfg.results_dir / "SRR0000001" / "ani" / "ani.tsv").is_file()
    assert not (cfg.results_dir / "SRR0000001" / "ani.partial").exists()
    assert cli.cmd_ani(cfg, args) == 0
    assert "0 jobs checked, 2 already had a result" in capsys.readouterr().out
    args.redo = True
    assert cli.cmd_ani(cfg, args) == 0
    assert "2 jobs checked" in capsys.readouterr().out
    _, rep = make_report(cfg, StateStore(cfg.state_dir))
    assert by(rep["bins"], job="SRR0000001", bin="bin.1")["ani_call"] == "known_species"
    # a broken database: the job is reported failed, the old result stays
    cfg = make(tmp, ani={"db": str(tmp / "missing"), "tiers": ["HQ"]}, **over)
    assert cli.cmd_ani(cfg, args) == 1
    assert "FAILED" in capsys.readouterr().out
    assert (cfg.results_dir / "SRR0000001" / "ani" / "ani.tsv").is_file()


def test_ani_failure_does_not_fail_the_job(tmp, alga):
    """The check is optional and can be run later: a broken catalog is recorded, the job
    and its placement finish."""
    db, extra = alga
    cfg = make(tmp, paths__genome_ani_src=str(GENOME_ANI_SRC),
               env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_BIN_EXTRA": str(extra)},
               ani={"db": str(tmp / "no such db"), "tiers": ["HQ"]})
    assert run(cfg, only=["SRR0000001"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done"
    assert "genome_ani" in st["stages"]["place"]["facts"]["ani_error"]
    assert not (cfg.results_dir / "SRR0000001" / "ani").exists()


def test_backfill_refused_while_runner_works(tmp, alga):
    from pilot_runner.system import RunnerLock
    db, _ = alga
    cfg = make(tmp, ani={"db": str(db)})
    cfg.data.mkdir(parents=True, exist_ok=True)
    lock = RunnerLock(cfg.data / "runner.lock")
    assert lock.acquire()
    try:
        args = argparse.Namespace(only=None, slice=None, limit=None, no_coassembly=False, redo=False)
        assert cli.cmd_ani(cfg, args) == 3
    finally:
        lock.release()


def test_backfilled_result_survives_a_new_archive(tmp, alga):
    """A job redone from archive (QC unchanged) keeps the ANI result the back-fill wrote."""
    db, extra = alga
    over = dict(paths__genome_ani_src=str(GENOME_ANI_SRC),
                env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_BIN_EXTRA": str(extra)})
    cfg = make(tmp, **over)
    assert run(cfg, only=["SRR0000001"]) == 0
    cfg = make(tmp, ani={"db": str(db), "tiers": ["HQ"]}, **over)
    args = argparse.Namespace(only=None, slice=None, limit=None, no_coassembly=False, redo=False)
    assert cli.cmd_ani(cfg, args) == 0
    cfg = make(tmp, **over)                        # [ani] off again, so the place step does not redo it
    StateStore(cfg.state_dir).reset_from("SRR0000001", "archive", "test")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert (cfg.results_dir / "SRR0000001" / "ani" / "ani.tsv").is_file()
    # redone from qc: the old result no longer matches and is dropped
    StateStore(cfg.state_dir).reset_from("SRR0000001", "qc", "test")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert not (cfg.results_dir / "SRR0000001" / "ani").exists()


def test_ani_inputs_use_cleaned_nuclear_contigs(tmp):
    from pilot_runner.stages import ani_inputs
    cfg = make(tmp, ani={"db": "x", "tiers": ["HQ", "MQ"]})
    qc, kept = tmp / "qc", tmp / "kept"
    qc.mkdir()
    kept.mkdir()
    (qc / "summary.tsv").write_text("bin\ttier\nb1\tHQ\nb2\tMQ\nb3\tLQ\nb4\tHQ\n")
    for b in ("b1", "b2", "b3", "b4"):
        (kept / f"{b}.fa").write_text(">c\nACGT\n")
    (qc / "b1.nuclear.fa").write_text(">c\nACGT\n")
    (qc / "b2.nuclear.fa").write_text("")
    got = ani_inputs(cfg, qc, kept)
    # b2's nuclear file is empty and b4 has none: no nuclear DNA, so not compared
    assert got == {"b1": qc / "b1.nuclear.fa"}
    for f in qc.glob("*.nuclear.fa"):
        f.unlink()
    # euk_qc ran with --no-fasta: whole bins
    assert ani_inputs(cfg, qc, kept) == {"b1": kept / "b1.fa", "b2": kept / "b2.fa", "b4": kept / "b4.fa"}


@pytest.mark.parametrize("caps", [False, True])
def test_report_two_species_mix_flags_and_caps_hq(tmp, caps):
    """genome_ani two_species_mix (12% or more of the bin closer to a second species): a review
    flag on every bin, the share in ani_mix_pct; with [report] mix_caps_hq an HQ bin is graded MQ
    (over MIMAG's 10%), and without it (the default) the grade stays."""
    cfg, store = setup(tmp, mix_caps_hq=caps)
    _, base = make_report(cfg, store)
    bins = [b for b in base["bins"] if b["job"] == "SRR0000002" and b["kind"] == "nuclear_bin"]
    assert any(b["tier"] == "HQ" for b in bins)
    rows = [dict(ani_row(b["bin"], "known_species", "97.30", "80.0", "GCA_9.1", "Microchloropsis gaditana",
                         flags="two_species_mix"), second_closer_pct="38.2", mix_with="Microchloropsis salina")
            for b in bins]
    write_ani(cfg.results_dir / "SRR0000002" / "ani", rows)
    _, rep = make_report(cfg, store)
    for b in bins:
        m = by(rep["bins"], job="SRR0000002", bin=b["bin"])
        assert "ani_two_species_mix" in m["needs_review"]
        assert m["ani_mix_pct"] == "38.2" and m["ani_mix_with"] == "Microchloropsis salina"
        assert m["qc_tier"] == b["qc_tier"]
        capped = caps and b["tier"] == "HQ"
        assert m["tier"] == ("MQ" if capped else b["tier"])
        assert ("two_species_mix_caps_hq" in m["needs_review"]) == capped


def test_bad_mix_caps_hq_setting(tmp):
    raw = base_config(tmp)
    raw["report"] = {"mix_caps_hq": "yes"}
    with pytest.raises(ConfigError, match="mix_caps_hq"):
        config_from_dict(raw)
