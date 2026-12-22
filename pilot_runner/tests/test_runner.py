import json
import math
import os
import shutil
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path

import pytest

from conftest import base_config, calls, write_toml
from pilot_runner import stages
from pilot_runner.config import ConfigError, config_from_dict
from pilot_runner.jobs import build_jobs, select_jobs
from pilot_runner.runner import Runner
from pilot_runner.state import StateStore
from pilot_runner.system import RunnerLock

SRC = str(Path(__file__).resolve().parents[1] / "src")


def make(tmp, **over):
    raw = base_config(tmp)
    for key, val in over.items():
        sec, _, name = key.partition("__")
        if name:
            raw.setdefault(sec, {})[name] = val
        else:
            raw[sec] = val
    return config_from_dict(raw)


def run(cfg, only=None, **kw):
    jobs = build_jobs(cfg)
    sel = select_jobs(jobs, cfg, only=only)
    return Runner(cfg, sel, all_jobs=jobs, **kw).run()


def state(cfg, job):
    return StateStore(cfg.state_dir).load(job)


def count(tmp, tool):
    return sum(1 for c in calls(tmp) if c["tool"] == tool)


@pytest.fixture(autouse=True)
def network_ok(monkeypatch):
    monkeypatch.setattr(stages, "network_up", lambda hosts: True)


# --------------------------------------------------------------------------- happy path

def test_linear_organelle_bin_is_typed_and_placed(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_MITO_BIN": "1"}, qc__organelle_min_kb=1.0)
    assert run(cfg, only=["SRR0000001"]) == 0
    qc = state(cfg, "SRR0000001")["stages"]["qc"]["facts"]
    assert qc["organelle_candidates"] == 2
    assert qc["organelles"] == {"plastid": 1, "mitochondrion": 1}
    placed = (cfg.results_dir / "SRR0000001" / "placement" / "bins.tsv").read_text()
    assert "bin.mito" in placed and "ns1circ0001" in placed
    # the solver's unitig depths reach both euk_qc runs, so organelles can be compared with nuclei
    depth = (cfg.results_dir / "SRR0000001" / "qc" / "contig_depth.tsv").read_text().splitlines()
    assert depth[0] == "contig\tdepth" and "c6\t900.00" in depth and "c1\t40.00" in depth
    for step in ("euk_qc", "organelles"):
        argv = (cfg.results_dir / "SRR0000001" / "qc" / step / "argv.txt").read_text().splitlines()
        assert argv[argv.index("--depth") + 1].endswith("contig_depth.tsv"), (step, argv)


def test_contig_depths_from_solver_paths(tmp):
    src = tmp / "contigs.paths.tsv"
    src.write_text("a\t1+:1000:10.0:*,2-:3000:30.0:*,3+:150:900.0:S\r\n"   # S left out: (10k+90k)/4k
                   "b\t4+:130:50.0:S,5+:120:60.0:S\n"                       # only S: use them
                   "c\tgarbage,6+:x:1:*\n"                                  # nothing usable: skipped
                   "\n")
    dst = tmp / "depth.tsv"
    assert stages.contig_depths(src, dst) == 2
    assert dst.read_text().splitlines() == ["contig\tdepth", "a\t25.00", "b\t54.80"]
    assert stages.contig_depths(tmp / "missing.tsv", tmp / "x.tsv") == 0


def test_organelle_track_off(tmp):
    cfg = make(tmp, qc__organelles=False)
    assert run(cfg, only=["SRR0000001"]) == 0
    qc = state(cfg, "SRR0000001")["stages"]["qc"]["facts"]
    assert "organelles" not in qc and "organelle_candidates" not in qc
    assert not (cfg.results_dir / "SRR0000001" / "qc" / "organelles").exists()
    # circles are still placed, as before
    assert "ns1circ0001" in (cfg.results_dir / "SRR0000001" / "placement" / "bins.tsv").read_text()


def test_full_run(tmp):
    cfg = make(tmp, coassembly=[{"name": "pond set", "runs": ["SRR0000001", "SRR0000004", "SRR0000099"]}])
    assert run(cfg) == 0
    for job in ("SRR0000001", "SRR0000002", "SRR0000004", "co_pond_set"):
        st = state(cfg, job)
        assert st["status"] == "done", (job, st)
        res = cfg.results_dir / job
        assert (res / "bins" / "kept_bins" / "bin.1.fa").is_file()
        assert (res / "qc" / "euk_qc" / "summary.tsv").is_file()
        assert (res / "placement" / "bins.tsv").is_file()
        assert not (cfg.work / job).exists(), "scratch is cleaned after archiving"
        assert not list(cfg.results_dir.glob("*.partial"))
    assert state(cfg, "SRR0000003")["status"] == "skipped"

    # small run prefetched, big run streamed with the spot cap from the probe
    f1 = state(cfg, "SRR0000001")["stages"]["fetch"]["facts"]["runs"][0]
    f2 = state(cfg, "SRR0000002")["stages"]["fetch"]["facts"]["runs"][0]
    assert f1["mode"] == "prefetch" and f2["mode"] == "stream"
    assert f2["max_spots"] == math.ceil(10e9 / 300)
    stream = [c for c in calls(tmp) if c["tool"] == "fastq-dump" and "-Z" not in c["args"]
              and c["args"][-1] == "SRR0000002"]
    assert stream[0]["args"][1] == str(math.ceil(10e9 / 300))

    # in a co-assembly each run gets a third of the cap, so runs above 3.3 Gbp and the
    # unknown-size extra are streamed, each cut to its share
    co = state(cfg, "co_pond_set")["stages"]["fetch"]["facts"]["runs"]
    assert [r["mode"] for r in co] == ["stream", "stream", "stream"]
    assert all(r["max_spots"] == math.ceil(10e9 / 3 / 300) for r in co)
    bm = [c for c in calls(tmp) if c["tool"] == "bm-graph"]
    co_call = [c for c in bm if "SRR0000099" in c["args"][c["args"].index("--pairs") + 1]][0]
    assert co_call["args"][co_call["args"].index("--pairs") + 1].count(";") == 2
    # bm-graph caps each run, not the job: each run's share of the cap (B5, second-pass review)
    assert co_call["args"][co_call["args"].index("--max-bases") + 1] == str(int(round(10e9 / 3)))
    single = [c for c in bm if c is not co_call]
    assert all(c["args"][c["args"].index("--max-bases") + 1] == str(int(10e9)) for c in single)

    assert count(tmp, "prefetch") == 2

    # QC: bins >= 3 kb are checked; the organelle circle skips QC but is placed
    qc = state(cfg, "SRR0000001")["stages"]["qc"]["facts"]
    assert qc["candidates"] == 2 and qc["tiers"] == {"HQ": 1, "rejected": 1} and qc["pass"] == ["bin.1"]
    placed = (cfg.results_dir / "SRR0000001" / "placement" / "bins.tsv").read_text()
    assert "bin.1" in placed and "ns1circ0001" in placed and "bin.2" not in placed

    # the organelle track: the circle is typed and paired; bin.3 (100 bp) is too small to be a candidate
    assert qc["organelle_candidates"] == 1 and qc["organelles"] == {"plastid": 1} and qc["organelles_paired"] == 1
    org = (cfg.results_dir / "SRR0000001" / "qc" / "organelles" / "organelles.tsv").read_text()
    assert "ns1circ0001\tcircle\tplastid" in org and "bin.3" not in org
    assert not (cfg.results_dir / "SRR0000001" / "qc" / "organelle_candidates").exists()
    org_call = [c for c in calls(tmp) if c["tool"] == "diamond"]
    assert org_call, "DIAMOND ran once per job on nuclear and organelle candidates together"

    summary = (cfg.data / "pilot_summary.tsv").read_text().splitlines()
    assert len(summary) == 1 + 5
    assert "\tdone\t" in summary[1]


def test_rrna_scan_and_graph_link_reach_euk_qc(tmp):
    """commands.rrna (euk_qc scan-rrna) and commands.rrna_links (euk_qc link-rrna, which needs
    the assembly graph still in scratch) write folders that euk_qc run gets as --rrna and
    --rrna-links. A QC redone from the archive has no graph: the link step is skipped."""
    fake = ["{python}", str(Path(__file__).parent / "fake_tools" / "fake_tool.py")]
    raw = base_config(tmp)
    raw["commands"]["rrna"] = fake + ["scan-rrna", "--bins", "{bins_dir}", "--out", "{out}",
                                      "--threads", "{threads}"]
    raw["commands"]["rrna_links"] = fake + ["link-rrna", "--graph", "{graph}", "--paths",
                                            "{solver_dir}/contigs.paths.tsv", "--out", "{out}"]
    cfg = config_from_dict(raw)
    assert run(cfg, only=["SRR0000001"]) == 0
    assert count(tmp, "scan-rrna") == 1 and count(tmp, "link-rrna") == 1
    qc_args = json.loads((cfg.results_dir / "SRR0000001" / "qc" / "euk_qc" / "argv.json").read_text())
    assert qc_args[qc_args.index("--rrna") + 1].endswith("rrna.out")
    assert qc_args[qc_args.index("--rrna-links") + 1].endswith("rrna_links.out")
    # both fixes together: the solver's contig depths go to the same euk_qc run as the rRNA tables
    assert qc_args[qc_args.index("--depth") + 1].endswith("contig_depth.tsv")
    assert (cfg.results_dir / "SRR0000001" / "qc" / "rrna_links.out" / "rrna_links.tsv").is_file()

    StateStore(cfg.state_dir).reset_from("SRR0000001", "qc", "test")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert count(tmp, "scan-rrna") == 2 and count(tmp, "link-rrna") == 1
    qc_args = json.loads((cfg.results_dir / "SRR0000001" / "qc" / "euk_qc" / "argv.json").read_text())
    assert "--rrna" in qc_args and "--rrna-links" not in qc_args


def test_fetch_runs_ahead_of_assembly(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_SLEEP": "bm-graph:1.5"})
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    seq = [(c["tool"], c["args"]) for c in calls(tmp)]
    second_fetch = next(i for i, (t, a) in enumerate(seq) if t == "prefetch" and a[0] == "SRR0000004")
    first_solver = next(i for i, (t, a) in enumerate(seq) if t == "solver")
    assert second_fetch < first_solver, "the next job is downloaded while the current one assembles"


def test_fetch_ahead_is_one_job(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_SLEEP": "solver:1.5"})
    assert run(cfg, only=["SRR0000001", "SRR0000002", "SRR0000004"]) == 0
    seq = [(c["tool"], c["args"]) for c in calls(tmp)]
    first_solver = next(i for i, (t, a) in enumerate(seq) if t == "solver")
    third = next(i for i, (t, a) in enumerate(seq) if t == "prefetch" and a[0] == "SRR0000004")
    assert third > first_solver, "only one job is downloaded ahead"


def test_disk_shortage_is_waited_out(tmp, monkeypatch):
    free = iter([0.0, 0.0] + [1e6] * 1000)
    monkeypatch.setattr(stages, "free_gb", lambda p: next(free))
    cfg = make(tmp, run__fetch_ahead=0, run__min_free_work_gb=1, run__disk_wait_hours=1)
    monkeypatch.setattr(stages.Context, "sleep", lambda self, s: None)
    assert run(cfg, only=["SRR0000001"]) == 0
    assert state(cfg, "SRR0000001")["status"] == "done"


def test_skipped_job_can_be_reopened(tmp):
    cfg = make(tmp)
    run(cfg, only=["SRR0000003"])
    assert state(cfg, "SRR0000003")["status"] == "skipped"
    StateStore(cfg.state_dir).reset_from("SRR0000003", "fetch", "test")
    assert state(cfg, "SRR0000003")["status"] == "pending"
    # and once single-end assembly is configured, a skipped single-end job runs by itself
    run(cfg, only=["SRR0000003"])
    assert state(cfg, "SRR0000003")["status"] == "skipped"
    fake = ["{python}", str(Path(__file__).parent / "fake_tools" / "fake_tool.py")]
    cfg.raw["commands"]["assemble_single"] = fake + ["bm-graph", "--out", "{out}", "--pairs", "{singles},{singles}"]
    cfg.raw["env"]["FAKE_SINGLE"] = "SRR0000003"
    assert run(cfg, only=["SRR0000003"]) == 0
    assert state(cfg, "SRR0000003")["stages"]["assemble"]["status"] == "done"
    bm = [c for c in calls(tmp) if c["tool"] == "bm-graph"][-1]
    assert bm["args"][bm["args"].index("--pairs") + 1].endswith("SRR0000003.fastq")


def test_corrupt_state_file_does_not_stop_the_batch(tmp):
    cfg = make(tmp)
    cfg.state_dir.mkdir(parents=True)
    (cfg.state_dir / "SRR0000001.json").write_text("{ not json")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert state(cfg, "SRR0000001")["status"] == "done"
    assert list(cfg.state_dir.glob("SRR0000001.json.corrupt-*"))


# --------------------------------------------------------------------------- failure and resume

def test_failed_step_then_retry(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_FAIL": "bm-graph:1"})
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and st["stages"]["assemble"]["status"] == "failed"
    assert "injected failure" in st["error"]
    assert state(cfg, "SRR0000004")["status"] == "done", "one failure does not stop the batch"

    assert run(cfg, only=["SRR0000001"]) == 0                    # failed jobs are left alone
    assert state(cfg, "SRR0000001")["status"] == "failed"
    assert run(cfg, only=["SRR0000001"], retry_failed=True) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done"
    assert st["stages"]["assemble"]["attempts"] == 2
    assert count(tmp, "prefetch") == 2, "the .sra on D: is reused; only the FASTQ is remade"


def test_failure_frees_scratch(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_FAIL": "bm-graph:1"})
    run(cfg, only=["SRR0000001"])
    job_dir = cfg.work / "SRR0000001"
    assert not (job_dir / "fetch").exists(), "a failed job must not keep its reads on the NVMe"
    assert not list(job_dir.glob("*.partial"))
    assert (cfg.logs_dir / "SRR0000001" / "assemble.log").is_file(), "the log is kept"


def test_retry_after_late_failure_keeps_assembly(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_FAIL": "diamond:1"})
    run(cfg, only=["SRR0000001"])
    assert state(cfg, "SRR0000001")["stages"]["qc"]["status"] == "failed"
    assert run(cfg, only=["SRR0000001"], retry_failed=True) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done"
    assert [st["stages"][s]["attempts"] for s in ("fetch", "assemble", "bin", "qc")] == [1, 1, 1, 2]


def test_failed_jobs_scratch_reclaimed_when_short(tmp, monkeypatch):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_FAIL": "solver:1"})
    run(cfg, only=["SRR0000001"])
    old = cfg.work / "SRR0000001"
    assert (old / "assemble").is_dir()
    # the next job finds the disk short until the failed job's leftovers are removed
    monkeypatch.setattr(stages, "free_gb", lambda p: 1e6 if not old.exists() else 0.0)
    assert run(cfg, only=["SRR0000004"]) == 0
    assert not old.exists()
    assert state(cfg, "SRR0000004")["status"] == "done"
    assert any("make room" in h for h in state(cfg, "SRR0000001")["history"])


def test_repeated_failures_at_one_step_stop_the_batch(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_FAIL": "solver:99"},
               run__stop_after_same_failures=2,
               coassembly=[{"name": "x", "runs": ["SRR0000001", "SRR0000004"]}])
    assert run(cfg, only=["SRR0000001", "SRR0000002", "SRR0000004", "co_x"]) == 4
    assert state(cfg, "SRR0000001")["status"] == "failed"
    assert state(cfg, "SRR0000002")["status"] == "failed"
    assert state(cfg, "SRR0000004")["stages"]["bin"]["status"] == "pending", "the batch stopped"


def test_file_error_fails_one_job_not_the_batch(tmp, monkeypatch):
    from pilot_runner import runner as runner_mod
    real = runner_mod.promote_dir

    def flaky(partial, final):
        if final.name == "bin" and "SRR0000001" in str(final):
            raise PermissionError("[WinError 32] file in use")
        return real(partial, final)
    monkeypatch.setattr(runner_mod, "promote_dir", flaky)
    cfg = make(tmp)
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "WinError 32" in st["error"]
    assert state(cfg, "SRR0000004")["status"] == "done"


def test_retried_job_does_not_block_download_ahead(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_FAIL": "bm-graph:1"})
    run(cfg, only=["SRR0000001"])
    assert state(cfg, "SRR0000001")["status"] == "failed"
    jobs = build_jobs(cfg)
    r = Runner(cfg, select_jobs(jobs, cfg, only=["SRR0000001", "SRR0000004"]), all_jobs=jobs,
               retry_failed=True)
    r._prepare()
    assert r._waiting_reads() == 0


def test_done_job_scratch_left_by_a_stop_is_removed(tmp):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    leftover = cfg.work / "SRR0000001" / "bin"
    leftover.mkdir(parents=True)
    run(cfg, only=["SRR0000001"])
    assert not (cfg.work / "SRR0000001").exists()


def test_split_spot_probe_counts_spots(tmp):
    cfg = make(tmp)
    cfg.raw["commands"]["probe"] = ["{python}", str(Path(__file__).parent / "fake_tools" / "fake_tool.py"),
                                    "fastq-dump", "--split-spot", "-X", "{probe_spots}", "-Z", "{acc}"]
    assert run(cfg, only=["SRR0000002"]) == 0
    f = state(cfg, "SRR0000002")["stages"]["fetch"]["facts"]["runs"][0]
    assert f["bases_per_spot"] == 300.0 and f["max_spots"] == math.ceil(10e9 / 300)


def test_default_probe_is_per_spot():
    from pilot_runner.config import DEFAULTS
    assert "--split-spot" not in DEFAULTS["commands"]["probe"]


def test_interrupted_step_is_redone(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_FAIL": "solver:1"},
               run__keep_failed_work=True)
    run(cfg, only=["SRR0000001"])
    store = StateStore(cfg.state_dir)
    # simulate a power cut in the middle of binning: step marked running, half-written output
    store.update("SRR0000001", lambda st: (st["stages"]["bin"].update(status="running"),
                                           st.update(status="running", error="")))
    junk = cfg.work / "SRR0000001" / "bin.partial"
    junk.mkdir(parents=True, exist_ok=True)
    (junk / "half.fa").write_text(">x\nAC")
    assert run(cfg, only=["SRR0000001"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done"
    assert any("interrupted" in h for h in st["history"])
    assert count(tmp, "bm-graph") == 1, "finished steps are not repeated"


def test_missing_scratch_is_rebuilt(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_FAIL": "solver:1"},
               run__keep_failed_work=True)
    run(cfg, only=["SRR0000001"])
    assert state(cfg, "SRR0000001")["stages"]["bin"]["status"] == "failed"
    assert not (cfg.work / "SRR0000001" / "fetch").exists(), "FASTQ deleted once the graph exists"
    import shutil
    shutil.rmtree(cfg.work / "SRR0000001" / "assemble")             # e.g. scratch wiped
    assert run(cfg, only=["SRR0000001"], retry_failed=True) == 0
    assert state(cfg, "SRR0000001")["status"] == "done"
    assert count(tmp, "bm-graph") == 2 and count(tmp, "fasterq-dump") == 2
    assert count(tmp, "prefetch") == 1, "the .sra on the data disk is reused"


def test_reset_of_archived_job_reuses_archived_bins(tmp):
    """Redoing QC on a finished job must not download and assemble it again (found in the dry run)."""
    cfg = make(tmp)
    assert run(cfg, only=["SRR0000001"]) == 0
    assert not (cfg.work / "SRR0000001").exists(), "scratch emptied after archiving"
    StateStore(cfg.state_dir).reset_from("SRR0000001", "qc", "test")
    assert run(cfg, only=["SRR0000001"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done"
    assert count(tmp, "bm-graph") == 1 and count(tmp, "prefetch") == 1 and count(tmp, "solver") == 1
    assert st["stages"]["qc"]["attempts"] == 2
    assert any("restored from the archive" in h for h in st["history"])
    res = cfg.results_dir / "SRR0000001"
    assert (res / "bins" / "kept_bins" / "bin.1.fa").is_file()
    placed = (res / "placement" / "bins.tsv").read_text()
    assert "bin.1" in placed and "ns1circ0001" in placed

    # redoing placement alone restores the archived QC as well
    StateStore(cfg.state_dir).reset_from("SRR0000001", "place", "test")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert count(tmp, "bm-graph") == 1 and count(tmp, "solver") == 1
    assert state(cfg, "SRR0000001")["stages"]["qc"]["attempts"] == 2

    # redoing binning needs the graph, which is not archived by default: assembled again
    StateStore(cfg.state_dir).reset_from("SRR0000001", "bin", "test")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert count(tmp, "bm-graph") == 2 and count(tmp, "solver") == 2


def test_reset_keeps_the_archived_graph(tmp):
    cfg = make(tmp, run__keep_graph=True)
    assert run(cfg, only=["SRR0000001"]) == 0
    graph = cfg.results_dir / "SRR0000001" / "graph" / "graph.gfa"
    assert graph.is_file()
    StateStore(cfg.state_dir).reset_from("SRR0000001", "qc", "test")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert graph.is_file(), "redoing QC must not drop the archived graph"
    # and binning can then be redone from the archived graph, without assembling again
    StateStore(cfg.state_dir).reset_from("SRR0000001", "bin", "test")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert count(tmp, "bm-graph") == 1 and count(tmp, "solver") == 2
    assert graph.is_file()


def test_stale_archive_is_not_restored(tmp):
    """QC redone in scratch, then placement fails and scratch is lost: the old archived QC must not come back."""
    import shutil
    cfg = make(tmp)
    assert run(cfg, only=["SRR0000001"]) == 0
    marker = cfg.results_dir / "SRR0000001" / "qc" / "OLD_QC"
    marker.write_text("v1")
    StateStore(cfg.state_dir).reset_from("SRR0000001", "qc", "test")
    real = stages.STAGE_FUNCS["place"]

    def boom(ctx, out):
        raise stages.StageError("placement broke")
    stages.STAGE_FUNCS["place"] = boom
    try:
        run(cfg, only=["SRR0000001"])
    finally:
        stages.STAGE_FUNCS["place"] = real
    assert state(cfg, "SRR0000001")["stages"]["place"]["status"] == "failed"
    shutil.rmtree(cfg.work / "SRR0000001", ignore_errors=True)    # e.g. reclaimed when short of space
    assert run(cfg, only=["SRR0000001"], retry_failed=True) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done"
    assert not (cfg.results_dir / "SRR0000001" / "qc" / "OLD_QC").exists(), "stale QC came back from the archive"
    assert not any("qc: output restored" in h for h in st["history"])


def test_archive_leaves_out_placement_scratch(tmp):
    cfg = make(tmp)

    real = stages.stage_place

    def place_with_work(ctx, out):
        facts = real(ctx, out)
        (out / "markers" / "work" / "extract").mkdir(parents=True)
        (out / "markers" / "work" / "extract" / "bin.fasta").write_text(">big copy\nACGT\n")
        (out / "markers" / "trees").mkdir(exist_ok=True)
        (out / "markers" / "trees" / "work").mkdir()   # only the top-level work folder is dropped
        return facts
    stages.STAGE_FUNCS["place"] = place_with_work
    try:
        assert run(cfg, only=["SRR0000001"]) == 0
    finally:
        stages.STAGE_FUNCS["place"] = real
    pl = cfg.results_dir / "SRR0000001" / "placement"
    assert (pl / "bins.tsv").is_file() and not (pl / "work").exists() and (pl / "trees" / "work").is_dir()


def test_summary_counts_unscored_bins(tmp):
    from pilot_runner.report import job_row
    from pilot_runner.jobs import Job, Run
    from pilot_runner.state import new_state
    st = new_state("SRR1")
    st["stages"]["qc"]["facts"] = {"candidates": 2, "tiers": {"unscored": 1, "rejected": 1}}
    row = job_row(Job("SRR1", [Run("SRR1")]), st)
    assert row["unscored"] == 1 and row["rejected"] == 1 and row["HQ"] == 0


def test_network_outage_is_waited_out(tmp, monkeypatch):
    seq = iter([False, False, True, True, True, True])
    monkeypatch.setattr(stages, "network_up", lambda hosts: next(seq, True))
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_FAIL": "prefetch:3"},
               network__retries=1)
    # 3 prefetch failures: the first while offline (not counted), then 2 online, of which 1 is allowed...
    assert run(cfg, only=["SRR0000001"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "fetch" in st["error"]
    # ...but with one more retry allowed it gets through
    cfg2 = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state2"), "FAKE_FAIL": "prefetch:3"},
                network__retries=2)
    seq2 = iter([False, True, True, True])
    monkeypatch.setattr(stages, "network_up", lambda hosts: next(seq2, True))
    assert run(cfg2, only=["SRR0000001"], retry_failed=True) == 0
    assert state(cfg2, "SRR0000001")["status"] == "done"


def test_long_outage_fails_job(tmp, monkeypatch):
    monkeypatch.setattr(stages, "network_up", lambda hosts: False)
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_FAIL": "prefetch:99"},
               network__offline_wait_hours=0.0001)
    run(cfg, only=["SRR0000001"])
    assert "network down" in state(cfg, "SRR0000001")["error"]


def test_timeout(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_SLEEP": "bm-graph:20"},
               timeouts_hours={"assemble": 0.0005})
    t0 = time.monotonic()
    run(cfg, only=["SRR0000001"])
    assert time.monotonic() - t0 < 15
    assert "timed out" in state(cfg, "SRR0000001")["error"]


def test_not_enough_disk(tmp, monkeypatch):
    monkeypatch.setattr(stages, "free_gb", lambda p: 5.0)
    cfg = make(tmp, run__min_free_work_gb=20, run__disk_wait_hours=0.0003, run__fastq_gb_per_gbp=2.4)
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "not enough space" in st["error"]
    assert count(tmp, "prefetch") == 0


def test_second_runner_refused(tmp):
    cfg = make(tmp)
    cfg.data.mkdir(parents=True)
    lock = RunnerLock(cfg.data / "runner.lock")
    assert lock.acquire()
    try:
        assert run(cfg) == 3
    finally:
        lock.release()


def test_stop_file_stops_after_current_step(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_SLEEP": "bm-graph:2"})

    def drop_stop():
        while count(tmp, "bm-graph") == 0:
            time.sleep(0.05)
        cfg.stop_file.write_text("")
    threading.Thread(target=drop_stop, daemon=True).start()
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["stages"]["assemble"]["status"] == "done"
    assert st["stages"]["bin"]["status"] == "pending"
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0      # STOP from last time is cleared
    assert state(cfg, "SRR0000001")["status"] == "done"
    assert state(cfg, "SRR0000004")["status"] == "done"


# --------------------------------------------------------------------------- real process kill

def _cli(tmp, cfg_raw, extra_env=None):
    path = tmp / "pilot.toml"
    write_toml(path, cfg_raw)
    env = dict(os.environ, PYTHONPATH=SRC + os.pathsep + os.environ.get("PYTHONPATH", ""))
    env.update(extra_env or {})
    kw = {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP} if os.name == "nt" else {"start_new_session": True}
    return subprocess.Popen([sys.executable, "-m", "pilot_runner", "run", "--config", str(path),
                             "--only", "SRR0000001"], env=env, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, **kw)


def _wait_for(pred, timeout=30):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        if pred():
            return True
        time.sleep(0.1)
    return False


@pytest.mark.parametrize("how", ["hard", "ctrl_c"])
def test_killed_runner_resumes(tmp, how):
    raw = base_config(tmp)
    raw["env"]["FAKE_SLEEP"] = "bm-graph:60"
    raw["network"]["check_hosts"] = ["127.0.0.1"]
    cfg = config_from_dict(raw)
    p = _cli(tmp, raw)
    assert _wait_for(lambda: count(tmp, "bm-graph") == 1), p.stdout.read() if p.poll() is not None else ""
    time.sleep(0.5)
    if how == "hard":   # like a power cut: the runner dies without warning
        # (On Linux the tool runs in its own session and outlives this kill; the resumed run
        # must still produce a clean result.)
        if os.name == "nt":
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True)
        else:
            os.killpg(p.pid, signal.SIGKILL)
    else:
        p.send_signal(signal.CTRL_BREAK_EVENT if os.name == "nt" else signal.SIGINT)
    p.wait(timeout=30)
    out = p.stdout.read()
    if how == "ctrl_c":
        assert p.returncode == 130, out
        assert state(cfg, "SRR0000001")["stages"]["assemble"]["status"] == "pending", out
    else:
        assert state(cfg, "SRR0000001")["stages"]["assemble"]["status"] == "running"
    assert state(cfg, "SRR0000001")["stages"]["fetch"]["status"] == "done"

    raw["env"]["FAKE_SLEEP"] = ""
    p2 = _cli(tmp, raw)
    out2, _ = p2.communicate(timeout=120)
    assert p2.returncode == 0, out2
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done", out2
    assert st["stages"]["fetch"]["attempts"] == 1
    assert st["stages"]["assemble"]["attempts"] == 2


# --------------------------------------------------------------------------- config and jobs

def test_config_errors(tmp):
    raw = base_config(tmp)
    raw["run"]["cap_gbpp"] = 3
    with pytest.raises(ConfigError, match="cap_gbpp"):
        config_from_dict(raw)
    raw = base_config(tmp)
    raw["commands"]["bin"] = ["{python}", "{nope}"]
    cfg = config_from_dict(raw)
    with pytest.raises(ConfigError, match="nope"):
        cfg.command("bin")
    raw = base_config(tmp)
    raw["commands"]["bin"] = "python -m x"
    with pytest.raises(ConfigError, match="list of strings"):
        config_from_dict(raw)


def test_job_selection(tmp):
    cfg = make(tmp, coassembly=[{"name": "x", "runs": ["SRR0000001", "SRR0000002"]}])
    jobs = build_jobs(cfg)
    assert [j.name for j in jobs] == ["SRR0000001", "SRR0000002", "SRR0000003", "SRR0000004", "co_x"]
    assert [j.name for j in select_jobs(jobs, cfg, slices=["A"])] == ["SRR0000002", "SRR0000004"]
    assert [j.name for j in select_jobs(jobs, cfg, limit=2)] == ["SRR0000001", "SRR0000002"]
    assert [r.cap_gbp for r in jobs[-1].runs] == [5.0, 5.0]
    with pytest.raises(ConfigError):
        select_jobs(jobs, cfg, only=["SRR9"])


def test_cli_plan_status_reset(tmp):
    raw = base_config(tmp)
    path = tmp / "pilot.toml"
    write_toml(path, raw)
    env = dict(os.environ, PYTHONPATH=SRC)
    out = subprocess.run([sys.executable, "-m", "pilot_runner", "plan", "--config", str(path)],
                         env=env, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    assert "SRR0000002:stream" in out.stdout and "SRR0000001:prefetch" in out.stdout
    out = subprocess.run([sys.executable, "-m", "pilot_runner", "reset", "--config", str(path),
                          "SRR0000002", "--skip"], env=env, capture_output=True, text=True)
    assert out.returncode == 0, out.stderr
    out = subprocess.run([sys.executable, "-m", "pilot_runner", "status", "--config", str(path)],
                         env=env, capture_output=True, text=True)
    assert "SRR0000002\tskipped" in out.stdout
    out = subprocess.run([sys.executable, "-m", "pilot_runner", "autostart", "--config", str(path)],
                         env=env, capture_output=True, text=True)
    assert "schtasks /Create" in out.stdout


def test_log_tail_shows_only_the_last_attempt(tmp):
    log = tmp / "x.log"
    log.write_text("\n$ tool a\nold error line\n[exit 1 after 1.0s]\n\n$ tool a\nnew error\n[exit 1 after 1.0s]\n")
    assert stages.log_tail(log) == "new error"


# --------------------------------------------------------------------------- review fixes

def test_archive_replace_keeps_old_archive_when_folder_is_locked(tmp, monkeypatch):
    """C1: a file held open in results/<job> must not cost the archived graph."""
    from pilot_runner import runner as runner_mod
    from pilot_runner import system
    job = "SRR0000001"
    cfg = make(tmp, run__keep_graph=True)
    assert run(cfg, only=[job]) == 0
    res = cfg.results_dir / job
    before = sorted(p.relative_to(res).as_posix() for p in res.rglob("*"))
    assert "graph/graph.gfa" in before
    StateStore(cfg.state_dir).reset_from(job, "place", "test")
    real_remove, real_replace = system.remove_tree, os.replace

    def remove_locked(path, retries=5):
        if Path(path) == res:  # Windows: rmtree deletes what it can, then gives up
            shutil.rmtree(res / "graph")
            shutil.rmtree(res / "bins")
            raise OSError(f"could not delete {path} (a program may still have a file open there)")
        return real_remove(path, retries)

    def replace_locked(src, dst):
        if Path(src) == res:  # Windows will not rename a folder with an open file inside
            raise PermissionError("[WinError 5] Access is denied")
        return real_replace(src, dst)
    monkeypatch.setattr(system, "remove_tree", remove_locked)
    monkeypatch.setattr(runner_mod, "remove_tree", remove_locked)
    monkeypatch.setattr(system.os, "replace", replace_locked)
    monkeypatch.setattr(system.time, "sleep", lambda s: None)
    run(cfg, only=[job])
    st = state(cfg, job)
    assert st["status"] == "failed" and st["stages"]["archive"]["status"] == "failed"
    assert sorted(p.relative_to(res).as_posix() for p in res.rglob("*")) == before
    monkeypatch.undo()
    monkeypatch.setattr(stages, "network_up", lambda hosts: True)
    assert run(cfg, only=[job], retry_failed=True) == 0
    assert state(cfg, job)["status"] == "done"
    assert (res / "graph" / "graph.gfa").is_file() and count(tmp, "bm-graph") == 1
    assert not (cfg.results_dir / (job + ".old")).exists()


def test_archive_moved_aside_is_recovered(tmp, monkeypatch):
    """C1: a crash between the two renames, or an .old that could not be deleted."""
    from pilot_runner import system
    job = "SRR0000001"
    cfg = make(tmp, run__keep_graph=True)
    assert run(cfg, only=[job]) == 0
    res = cfg.results_dir / job
    old = cfg.results_dir / (job + ".old")
    # an .old that cannot be deleted leaves the job done, with the new archive in place
    StateStore(cfg.state_dir).reset_from(job, "archive", "test")
    real_remove = system.remove_tree

    def remove_locked(path, retries=5):
        if Path(path) == old:
            raise OSError(f"could not delete {path}")
        return real_remove(path, retries)
    monkeypatch.setattr(system, "remove_tree", remove_locked)
    assert run(cfg, only=[job]) == 0
    monkeypatch.undo()
    monkeypatch.setattr(stages, "network_up", lambda hosts: True)
    assert state(cfg, job)["status"] == "done" and (res / "graph" / "graph.gfa").is_file()
    assert old.is_dir()
    run(cfg, only=[job])           # tidied at the next start
    assert not old.exists() and (res / "graph" / "graph.gfa").is_file()
    # a crash after the old archive was moved aside and before the new one moved in
    os.replace(res, old)
    run(cfg, only=[job])
    assert not old.exists() and (res / "graph" / "graph.gfa").is_file()


def test_locked_leftover_partial_does_not_stop_the_runner(tmp, monkeypatch):
    """C2: a leftover folder Windows will not release is logged, not fatal."""
    from pilot_runner import runner as runner_mod
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    (cfg.work / "SRR0000001" / "bin").mkdir(parents=True)      # done job's scratch
    (cfg.work / "SRR0000002" / "fetch.partial").mkdir(parents=True)
    real = runner_mod.remove_tree

    def locked(path, retries=5):
        p = Path(path)
        if p.name.endswith(".partial") and p.parent.name == "SRR0000002" or p == cfg.work / "SRR0000001":
            raise OSError(f"could not delete {path} (a program may still have a file open there)")
        return real(path, retries)
    monkeypatch.setattr(runner_mod, "remove_tree", locked)
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    assert state(cfg, "SRR0000004")["status"] == "done"


@pytest.mark.skipif(not hasattr(os, "wait4"), reason="per-process rusage needs os.wait4")
def test_peak_ram_is_per_tool(tmp):
    """C3: a small tool after a big one reports its own peak, not the big one's."""
    from pilot_runner.system import run_tool
    small = [sys.executable, "-c", "pass"]
    big = [sys.executable, "-c", "b = bytearray(400 * 1024 * 1024); b[::4096] = b'x' * len(b[::4096])"]
    first = run_tool(small, tmp / "l.log").peak_ram_gb
    peak = run_tool(big, tmp / "l.log").peak_ram_gb
    after = run_tool(small, tmp / "l.log").peak_ram_gb
    assert first < 0.1 and peak > 0.35 and after < 0.1
    res = run_tool([sys.executable, "-c", "import sys; sys.exit(3)"], tmp / "l.log")
    assert res.returncode == 3


def test_duplicate_job_names_are_refused(tmp):
    """C4: two jobs must never share a state file and folders."""
    from conftest import ROWS, write_shortlist
    cfg = make(tmp, coassembly=[{"name": "pond a", "runs": ["SRR0000001"]},
                                {"name": "pond_a", "runs": ["SRR0000002"]}])
    with pytest.raises(ConfigError, match="co_pond_a"):
        build_jobs(cfg)
    cfg = make(tmp, coassembly=[{"name": "Pond", "runs": ["SRR0000001"]},
                                {"name": "pond", "runs": ["SRR0000002"]}])
    with pytest.raises(ConfigError, match="ignoring case"):
        build_jobs(cfg)
    cfg = make(tmp)
    write_shortlist(tmp / "shortlist.csv", ROWS + [(5, "SRR0000001", "A_coverage_ready", 4.0, "PAIRED")])
    with pytest.raises(ConfigError, match="SRR0000001"):
        build_jobs(cfg)


def test_coassembly_finds_shortlist_rows_with_stray_spaces(tmp):
    """C4: by_acc is keyed by the stripped accession, like the jobs."""
    from conftest import ROWS, write_shortlist
    rows = [r if r[1] != "SRR0000003" else (r[0], " SRR0000003 ", *r[2:]) for r in ROWS]
    cfg = make(tmp, coassembly=[{"name": "x", "runs": ["SRR0000003", "SRR0000004"]}])
    write_shortlist(tmp / "shortlist.csv", rows)
    co = {j.name: j for j in build_jobs(cfg)}["co_x"]
    assert [(r.acc, r.gbp_total, r.layout) for r in co.runs] == [("SRR0000003", 2.0, "SINGLE"),
                                                                 ("SRR0000004", 8.0, "PAIRED")]


def test_job_names_that_clash_with_runner_folders_are_refused(tmp):
    """A co-assembly named like another job's '.old' or '.partial' folder, or with a
    trailing dot that Windows drops, would share that job's folders."""
    for name, match in (("lake.old", r"\.old"), ("lake.PARTIAL", r"\.partial"),
                        ("lake.Old", r"\.old"), ("lake.", "dot or space")):
        cfg = make(tmp, coassembly=[{"name": "lake", "runs": ["SRR0000001"]},
                                    {"name": name, "runs": ["SRR0000002"]}])
        with pytest.raises(ConfigError, match=match):
            build_jobs(cfg)
    cfg = make(tmp, coassembly=[{"name": "lake.oldest", "runs": ["SRR0000001"]}])
    assert "co_lake.oldest" in {j.name for j in build_jobs(cfg)}


def test_startup_tidies_only_known_jobs_aside_folders(tmp):
    """Start-up recovery looks only at '<job>.old' for the configured jobs, never at
    another folder that happens to end in '.old'."""
    cfg = make(tmp)
    job = "SRR0000001"
    other, other_old = cfg.results_dir / "co_lake", cfg.results_dir / "co_lake.old"
    for d in (other, other_old):
        d.mkdir(parents=True)
        (d / "keep.txt").write_text(d.name, encoding="utf-8")
    assert run(cfg, only=[job]) == 0
    assert (other_old / "keep.txt").read_text(encoding="utf-8") == "co_lake.old"
    # a known job's stale aside is still tidied
    stale = cfg.results_dir / (job + ".old")
    stale.mkdir()
    run(cfg, only=[job])
    assert not stale.exists() and (cfg.results_dir / job).is_dir()
    assert other_old.is_dir()


def test_promote_dir_moves_a_locked_stale_aside_out_of_the_way(tmp, monkeypatch):
    """A stale '<final>.old' that cannot be deleted does not fail the step: it is renamed
    to '<final>.old.<time>' and the new folder goes in. If that rename fails too, it raises."""
    from pilot_runner import system
    final, partial = tmp / "res" / "job", tmp / "res" / "job.partial"
    old = system.aside_dir(final)
    for d, text in ((final, "current"), (old, "stale"), (partial, "new")):
        d.mkdir(parents=True)
        (d / "f.txt").write_text(text, encoding="utf-8")
    real_remove, real_replace = system.remove_tree, os.replace

    def remove_locked(path, retries=5):
        if Path(path) == old:
            raise OSError(f"could not delete {path}")
        return real_remove(path, retries)
    monkeypatch.setattr(system, "remove_tree", remove_locked)
    monkeypatch.setattr(system.time, "sleep", lambda s: None)
    system.promote_dir(partial, final)
    assert (final / "f.txt").read_text(encoding="utf-8") == "new" and not partial.exists()
    moved = [p for p in final.parent.iterdir() if p.name.startswith("job.old.")]
    assert len(moved) == 1 and (moved[0] / "f.txt").read_text(encoding="utf-8") == "stale"
    # the old archive moved aside during this promote is now stuck too: handled the same way
    assert not old.exists() or (old / "f.txt").read_text(encoding="utf-8") == "current"

    # both the delete and the rename refused: the step fails and nothing is touched
    shutil.rmtree(old, ignore_errors=True)
    old.mkdir()
    partial.mkdir()

    def replace_locked(src, dst):
        if Path(src) == old:
            raise PermissionError("[WinError 5] Access is denied")
        return real_replace(src, dst)
    monkeypatch.setattr(system.os, "replace", replace_locked)
    with pytest.raises(OSError):
        system.promote_dir(partial, final)
    assert partial.is_dir() and old.is_dir() and (final / "f.txt").read_text(encoding="utf-8") == "new"
def test_linked_18s_becomes_its_own_placement_input(tmp_path):
    links = tmp_path / "qc" / "rrna_links.out"
    links.mkdir(parents=True)
    inp = tmp_path / "input"
    inp.mkdir()
    assert stages._linked_18s_inputs(tmp_path / "qc", {"b1"}, inp) == 0     # an older job without the file
    (links / "linked_18s.fa").write_text(">b1|rdna3|u8\nACGT\n>b9|rdna4|u9\nGGGG\n>b1|rdna5|u7\nTTTT\n")
    assert stages._linked_18s_inputs(tmp_path / "qc", {"b1"}, inp) == 1     # b9 was rejected: left out
    assert [f.name for f in inp.iterdir()] == ["b1__linked_18S.fa"]
    assert (inp / "b1__linked_18S.fa").read_text() == ">b1_rdna3_u8\nACGT\n>b1_rdna5_u7\nTTTT\n"
