"""Assemble on one machine (`run --until assemble`), finish on another (`import-graphs`)."""

import json
import shutil
from pathlib import Path

import pytest

from conftest import base_config, write_toml
from pilot_runner import cli, stages
from pilot_runner.config import config_from_dict
from pilot_runner.jobs import build_jobs, select_jobs
from pilot_runner.runner import Runner
from pilot_runner.state import StateStore
from pilot_runner.transfer import MANIFEST, ImportProblem, import_graph

JOB = "SRR0000001"


@pytest.fixture(autouse=True)
def network_ok(monkeypatch):
    monkeypatch.setattr(stages, "network_up", lambda hosts: True)


def machine(tmp, name, **run_over):
    """One machine: its own scratch, data disk and fake-tool log, as a config."""
    base = tmp / name
    base.mkdir()
    raw = base_config(base)
    raw["run"].update(run_over)
    (base / "fake_state").mkdir()   # normally made by the first fake download or assembly
    return raw, config_from_dict(raw)


def tools_called(raw, tool):
    p = Path(raw["env"]["FAKE_STATE"]) / "calls.jsonl"
    if not p.exists():
        return 0
    return sum(1 for l in p.read_text().splitlines() if json.loads(l)["tool"] == tool)


def run(cfg, only=None, **kw):
    jobs = build_jobs(cfg)
    return Runner(cfg, select_jobs(jobs, cfg, only=only), all_jobs=jobs, **kw).run()


def st(cfg, job=JOB):
    return StateStore(cfg.state_dir).load(job)


def cloud_export(tmp, only=(JOB,), **run_over):
    raw, cfg = machine(tmp, "cloud", **run_over)
    assert run(cfg, only=list(only), until="assemble") == 0
    return raw, cfg, cfg.data / "graphs"


def test_until_assemble_exports_and_stops(tmp):
    raw, cfg, out = cloud_export(tmp, only=[JOB, "SRR0000004"])
    for job in (JOB, "SRR0000004"):
        s = st(cfg, job)
        assert s["stages"]["assemble"]["status"] == "done"
        assert s["stages"]["bin"]["status"] == "pending"
        m = json.loads((out / job / MANIFEST).read_text())
        assert m["job"] == job and m["cap_gbp"] == 10 and m["files"]
        assert m["assemble"]["facts"] is not None and m["fetch"]["facts"]["runs"]
        assert not (cfg.work / job).exists()          # scratch freed after export
    assert tools_called(raw, "bm-graph") == 2
    # nothing after assembly ran on the cloud machine
    assert not (cfg.results_dir / JOB).exists()
    # a second run does nothing
    assert run(cfg, only=[JOB], until="assemble") == 0
    assert tools_called(raw, "bm-graph") == 2


def test_graph_exported_by_an_earlier_machine_is_not_made_again(tmp):
    _, _, out = cloud_export(tmp)
    # a new machine (after a spot interruption) that has only the manifest back from the bucket
    raw, cfg2 = machine(tmp, "cloud2")
    (cfg2.data / "graphs" / JOB).mkdir(parents=True)
    shutil.copy2(out / JOB / MANIFEST, cfg2.data / "graphs" / JOB / MANIFEST)
    assert run(cfg2, only=[JOB, "SRR0000004"], until="assemble") == 0
    assert tools_called(raw, "bm-graph") == 1                 # only the job not yet exported
    assert (cfg2.data / "graphs" / "SRR0000004" / MANIFEST).is_file()


def test_import_then_run_starts_at_binning(tmp):
    _, _, out = cloud_export(tmp)
    raw, pc = machine(tmp, "pc")
    job = next(j for j in build_jobs(pc) if j.name == JOB)
    assert import_graph(pc, StateStore(pc.state_dir), job, out / JOB) == "imported"
    s = st(pc)
    assert s["stages"]["fetch"]["status"] == s["stages"]["assemble"]["status"] == "done"
    assert s["stages"]["assemble"]["facts"]["where"] == "imported"
    assert run(pc, only=[JOB]) == 0
    s = st(pc)
    assert s["status"] == "done"
    assert tools_called(raw, "bm-graph") == 0              # never assembled on the PC
    assert tools_called(raw, "prefetch") == 0 and tools_called(raw, "fastq-dump") == 0
    assert s["stages"]["bin"]["facts"]["bins"] >= 1
    assert s["stages"]["assemble"]["seconds"] is not None  # the cloud's timing is kept for the report


def test_imported_graph_is_kept_with_keep_graph(tmp):
    _, _, out = cloud_export(tmp)
    _, pc = machine(tmp, "pc", keep_graph=True)
    job = next(j for j in build_jobs(pc) if j.name == JOB)
    import_graph(pc, StateStore(pc.state_dir), job, out / JOB)
    assert run(pc, only=[JOB]) == 0
    assert (pc.results_dir / JOB / "graph").is_dir()


def test_damaged_or_incomplete_graph_is_refused(tmp):
    _, _, out = cloud_export(tmp)
    _, pc = machine(tmp, "pc")
    job = next(j for j in build_jobs(pc) if j.name == JOB)
    store = StateStore(pc.state_dir)
    f = next(p for p in (out / JOB / "graph").rglob("*") if p.is_file())
    original = f.read_bytes()
    f.write_bytes(original[:-1] + bytes([original[-1] ^ 1]) if original else b"x")
    with pytest.raises(ImportProblem, match="checksum|bytes"):
        import_graph(pc, store, job, out / JOB)
    f.unlink()
    with pytest.raises(ImportProblem, match="missing"):
        import_graph(pc, store, job, out / JOB)
    assert store.load(JOB)["stages"]["assemble"]["status"] == "pending"


def test_other_read_cap_is_refused_unless_forced(tmp):
    _, _, out = cloud_export(tmp, cap_gbp=3)
    _, pc = machine(tmp, "pc")
    job = next(j for j in build_jobs(pc) if j.name == JOB)
    store = StateStore(pc.state_dir)
    with pytest.raises(ImportProblem, match="read cap"):
        import_graph(pc, store, job, out / JOB)
    assert import_graph(pc, store, job, out / JOB, force=True) == "imported"


def test_wrong_job_folder_is_refused(tmp):
    _, _, out = cloud_export(tmp)
    _, pc = machine(tmp, "pc")
    other = next(j for j in build_jobs(pc) if j.name == "SRR0000004")
    with pytest.raises(ImportProblem):
        import_graph(pc, StateStore(pc.state_dir), other, out / JOB)


def test_already_assembled_here_is_skipped(tmp):
    _, _, out = cloud_export(tmp)
    raw, pc = machine(tmp, "pc")
    assert run(pc, only=[JOB]) == 0
    job = next(j for j in build_jobs(pc) if j.name == JOB)
    store = StateStore(pc.state_dir)
    assert import_graph(pc, store, job, out / JOB).startswith("skipped")
    # forced: the cloud graph replaces it and the job is redone from binning
    assert import_graph(pc, store, job, out / JOB, force=True) == "imported"
    assert store.load(JOB)["status"] == "pending"
    before = tools_called(raw, "bm-graph")
    assert run(pc, only=[JOB]) == 0
    assert tools_called(raw, "bm-graph") == before
    assert store.load(JOB)["status"] == "done"


def test_cli_import_graphs(tmp, capsys):
    _, _, out = cloud_export(tmp, only=[JOB, "SRR0000004"])
    # a copy as it would arrive on the PC, plus one damaged job
    arrived = tmp / "download"
    shutil.copytree(out, arrived)
    f = next(p for p in (arrived / "SRR0000004" / "graph").rglob("*") if p.is_file())
    f.write_bytes(f.read_bytes() + b"!")
    raw, _ = machine(tmp, "pc")
    toml = tmp / "pc.toml"
    write_toml(toml, raw)
    rc = cli.main(["import-graphs", "--config", str(toml), "--from", str(arrived)])
    text = capsys.readouterr().out
    assert rc == 1
    assert f"{JOB}: imported" in text and "SRR0000004: NOT imported" in text
    pc = config_from_dict(raw)
    assert st(pc)["stages"]["assemble"]["status"] == "done"
    assert st(pc, "SRR0000004")["stages"]["assemble"]["status"] == "pending"
