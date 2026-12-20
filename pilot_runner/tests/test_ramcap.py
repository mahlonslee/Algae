"""The assembler memory cap (ramcap.py and stages._assemble_capped)."""
import json
import sys
import time

import pytest

from conftest import calls
from pilot_runner import ramcap, stages
from pilot_runner.config import ConfigError
from pilot_runner.report import COLUMNS
from pilot_runner.system import IS_WINDOWS, run_tool
from test_runner import make, run, state

MODEL = ramcap.RamModel()

# What the PC measured (bm-graph's own log, 12 threads): read cap (Gbp), solid k=19 k-mers, the
# largest "max footprint" (peak commit, GB) of the run, and whether that is only a lower bound.
# The biocrust's first run, at 10 Gbp, was stopped by hand during k=49 at 105.40 GB (its peak,
# at the k=31 table); the rerun at 6.25 Gbp finished at 52.98 GB, also at the k=31 table.
MEASURED = {
    "SRR37784535 Phaeodactylum": (10, 96_552_393, 27.24, False),
    "SRR7526649 Chlamydomonas": (10, 134_849_756, 25.85, False),
    "ERR13834996 Nannochloropsis": (10, 538_743_551, 31.90, False),
    "SRR35626486 soil": (10, 605_848_038, 34.77, False),
    "SRR10948661 biocrust 10 Gbp": (10, 1_516_517_234, 105.40, True),
    "SRR10948661 biocrust 6.25 Gbp": (6.25, 970_885_471, 52.98, False),
}
SOIL = MEASURED["SRR35626486 soil"][1]
BIOCRUST = MEASURED["SRR10948661 biocrust 10 Gbp"][1]

BIOCRUST_LOG = """\
$ bm-graph.exe --out X --threads 12 --pairs a,b --max-bases 10000000000 --max-ram-gb 46
[bm-flowrasm] 1 samples, k list [21, 31, 49, 73, 95, 119], 12 threads (gf2=true)
[bm-flowrasm] loaded 66225166 reads, 10000000066 bp, median length 151 (34.4s)
[reads] spilled q2 (2.50 GB) to unlinked temp file (0 GB RSS)
[table k=19] distinct 1782032046 solid 1516517234 (min_count 2) [sk_part=92.8s l2_cnt=356.9s]
"""
SOIL_LOG = BIOCRUST_LOG.replace("distinct 1782032046 solid 1516517234", "distinct 615618728 solid 605848038")


def watch_for(path, **kw):
    args = dict(model=MODEL, target_gb=41.4, hard_gb=46, cap_gbp=10, min_cap_gbp=4)
    args.update(kw)
    return ramcap.AssemblyWatch(path, 0, **args)


# ------------------------------------------------------------------ the model

@pytest.mark.parametrize("name", list(MEASURED))
def test_model_matches_the_measured_runs(name):
    gbp, solid, peak, lower_bound = MEASURED[name]
    if lower_bound:
        assert MODEL.predict(gbp, solid) >= peak, name
    else:
        assert MODEL.predict(gbp, solid) == pytest.approx(peak, abs=2.5), name


def test_biocrust_is_predicted_over_the_cap_at_6_25_gbp():
    # the first model put it at 41.2 GB, and the PC measured 52.98
    assert MODEL.predict(6.25, MEASURED["SRR10948661 biocrust 6.25 Gbp"][1]) > 46
    # and from its 10 Gbp count alone, as the runner sees it before choosing a lower cap
    assert MODEL.predict(6.25, MODEL.solid_at(BIOCRUST, 10, 6.25)) > 46


def test_exponent_matches_the_biocrust_pair():
    assert MODEL.solid_at(BIOCRUST, 10, 6.25) == pytest.approx(MEASURED["SRR10948661 biocrust 6.25 Gbp"][1],
                                                               rel=0.02)


def test_soil_keeps_10_gbp_and_biocrust_drops_to_about_5():
    target = 46 * 0.9
    assert MODEL.cap_for(target, SOIL, 10) == 10
    for name in ("SRR37784535 Phaeodactylum", "SRR7526649 Chlamydomonas", "ERR13834996 Nannochloropsis"):
        assert MODEL.cap_for(target, MEASURED[name][1], 10) == 10, name
    cap = MODEL.cap_for(target, BIOCRUST, 10)
    assert 4.5 <= cap <= 5.75 and cap < 6.25
    solid = MODEL.solid_at(BIOCRUST, 10, cap)
    assert MODEL.predict(cap, solid) <= target < MODEL.predict(cap + 0.25, MODEL.solid_at(solid, cap, cap + 0.25))
    # the 6.25 Gbp rerun's own count gives the same answer
    assert MODEL.cap_for(target, MEASURED["SRR10948661 biocrust 6.25 Gbp"][1], 6.25) == cap


def test_scale_lowers_the_cap_and_nothing_fits_returns_zero():
    assert MODEL.cap_for(41.4, BIOCRUST, 10, scale=1.3) < MODEL.cap_for(41.4, BIOCRUST, 10)
    assert MODEL.cap_for(0.5, BIOCRUST, 10) == 0


# ------------------------------------------------------------------ reading the log

def test_watch_stops_the_biocrust_at_its_k19_line(tmp):
    log = tmp / "assemble.log"
    log.write_text(BIOCRUST_LOG)
    w = watch_for(log)
    assert w() == "complexity"
    assert w.solid == 1516517234 and w.loaded_gbp == pytest.approx(10.0)
    assert w.predicted_gb == pytest.approx(119.3, abs=0.5)
    assert "predict a peak of 119.3 GB (target 41.4 GB)" in w.detail


def test_watch_lets_the_soil_run(tmp):
    log = tmp / "assemble.log"
    log.write_text(SOIL_LOG)
    w = watch_for(log)
    assert w() is None and w.predicted_gb == pytest.approx(35.0, abs=0.5)


def test_watch_reads_lines_as_they_arrive_and_from_its_offset(tmp):
    log = tmp / "assemble.log"
    log.write_text(BIOCRUST_LOG)                       # an earlier attempt's output
    w = ramcap.AssemblyWatch(log, log.stat().st_size, MODEL, 41.4, 46, 10, 4)
    assert w() is None and w.solid is None
    with open(log, "a") as fh:
        fh.write("[table k=19] distinct 615618728 solid 6058")   # half a line: not read yet
    assert w() is None and w.solid is None
    with open(log, "a") as fh:
        fh.write("48038 (min_count 2)\r\n")
    assert w() is None and w.solid == 605848038


def test_watch_stops_on_a_mem_line_above_the_cap(tmp):
    log = tmp / "assemble.log"
    log.write_text(SOIL_LOG + "[mem] k=21 table+unitigs peak 53.59 GB | now rss 43.04 footprint 44.16 "
                              "| max footprint 61.17 GB\n")
    w = watch_for(log)
    assert w() == "over" and w.observed_gb == pytest.approx(61.17)


def test_watch_stops_on_process_memory_and_notes_allocation_failures(tmp):
    log = tmp / "assemble.log"
    log.write_text("memory allocation of 1073741824 bytes failed\n")
    w = watch_for(log)
    assert w(123, 40.0) is None and w.oom_seen
    assert w(123, 47.5) == "over"


def test_watch_does_not_lower_below_the_minimum_cap(tmp):
    log = tmp / "assemble.log"
    # bm-graph loads a few bp past --max-bases, as in the real log line above
    log.write_text(BIOCRUST_LOG.replace("10000000066 bp", "4000000066 bp"))
    w = watch_for(log, cap_gbp=4, min_cap_gbp=4, scale=2.0)
    assert w() is None and w.predicted_gb > 41.4


def test_watch_does_not_restart_a_sample_smaller_than_the_minimum_cap(tmp):
    log = tmp / "assemble.log"
    log.write_text(BIOCRUST_LOG.replace("10000000066 bp", "3000000000 bp"))
    w = watch_for(log, cap_gbp=10, min_cap_gbp=4)      # lowering the cap to 4 Gbp would change nothing
    assert w() is None and w.predicted_gb > 41.4 and w.loaded_gbp == pytest.approx(3.0)


# ------------------------------------------------------------------ run_tool's monitor

def test_monitor_stops_the_tool(tmp):
    seen = []

    def monitor(pid, gb):
        seen.append((pid, gb))
        return "enough" if len(seen) >= 2 else None
    t0 = time.monotonic()
    res = run_tool([sys.executable, "-c", "import time; time.sleep(60)"], tmp / "t.log", monitor=monitor)
    assert res.killed_reason == "enough" and time.monotonic() - t0 < 20
    assert res.returncode != 0 and all(isinstance(p, int) for p, _ in seen)


@pytest.mark.skipif(not IS_WINDOWS, reason="job object memory limits are Windows only")
def test_windows_job_memory_limit_stops_a_big_allocation(tmp):
    res = run_tool([sys.executable, "-c", "x = bytearray(600_000_000); print('allocated')"], tmp / "w.log",
                   memory_limit_gb=0.3)
    assert res.returncode != 0
    # the log also holds the command line, which contains print('allocated'); look for the output line only
    lines = [l.strip() for l in (tmp / "w.log").read_text(errors="replace").splitlines()]
    assert "allocated" not in lines


# ------------------------------------------------------------------ the assemble step

def capped(tmp, **env):
    e = {"FAKE_STATE": str(tmp / "fake_state")}
    e.update(env)
    return make(tmp, env=e, run__max_ram_gb=46)


def bm_caps(tmp):
    return [int(c["args"][c["args"].index("--max-bases") + 1]) / 1e9 for c in calls(tmp) if c["tool"] == "bm-graph"]


def test_complex_sample_is_restarted_at_a_lower_read_cap(tmp):
    cfg = capped(tmp, FAKE_BM_SOLID="1516517234", FAKE_BM_HOLD="30")
    t0 = time.monotonic()
    assert run(cfg, only=["SRR0000001"]) == 0
    caps = bm_caps(tmp)
    assert caps[0] == 10 and len(caps) == 2 and 4.5 <= caps[1] <= 5.75, caps
    a = state(cfg, "SRR0000001")["stages"]["assemble"]
    assert a["status"] == "done" and a["attempts"] == 1        # one step, two assembler runs
    f = a["facts"]
    assert f["read_cap_gbp"] == caps[1] and f["full_cap_gbp"] == 10
    assert [x["outcome"] for x in f["ram_attempts"]] == ["complexity", "ok"]
    assert f["ram_attempts"][0]["seconds"] < 25, "stopped at the k=19 line, not after the hold"
    assert f["predicted_peak_gb"] <= 41.4 and "k=19 solid k-mers" in f["cap_reason"]
    assert time.monotonic() - t0 < 90
    probe = json.loads((cfg.logs_dir / "SRR0000001" / "ram_probe.json").read_text())
    assert probe["at_gbp"] == pytest.approx(caps[1], abs=0.01) and probe["solid_k19"] > 0
    summary = (cfg.data / "pilot_summary.tsv").read_text().splitlines()
    row = dict(zip(summary[0].split("\t"), summary[1].split("\t")))
    assert float(row["read_cap_gbp"]) == caps[1]


def test_a_known_complexity_starts_at_the_lower_cap(tmp):
    cfg = capped(tmp, FAKE_BM_SOLID="1516517234")
    p = ramcap.probe_path(cfg.logs_dir, "SRR0000001")
    ramcap.save_probe(p, {"solid_k19": 1516517234, "at_gbp": 10.0, "scale": 1.0})
    assert run(cfg, only=["SRR0000001"]) == 0
    caps = bm_caps(tmp)
    assert len(caps) == 1 and 4.5 <= caps[0] <= 5.75
    f = state(cfg, "SRR0000001")["stages"]["assemble"]["facts"]
    assert f["cap_reason"] == "complexity known from an earlier attempt"


def test_simple_sample_runs_once_at_the_full_cap(tmp):
    cfg = capped(tmp, FAKE_BM_SOLID="605848038")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert bm_caps(tmp) == [10]
    f = state(cfg, "SRR0000001")["stages"]["assemble"]["facts"]
    assert f["read_cap_gbp"] == 10 and "ram_attempts" not in f
    assert f["predicted_peak_gb"] == pytest.approx(35.0, abs=0.5)


def test_overrun_without_a_k19_count_backs_off(tmp):
    cfg = capped(tmp, FAKE_BM_OVER_ABOVE="8", FAKE_BM_HOLD="30")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert bm_caps(tmp) == [10, 7.0]
    f = state(cfg, "SRR0000001")["stages"]["assemble"]["facts"]
    assert [x["outcome"] for x in f["ram_attempts"]] == ["over", "ok"]
    assert f["ram_attempts"][0]["seconds"] < 25


def test_overrun_after_a_passing_prediction_scales_the_model(tmp):
    # predicted 34 GB at 10 Gbp, but the run reports 61 GB: the sample is bigger than the model says
    cfg = capped(tmp, FAKE_BM_SOLID="605848038", FAKE_BM_OVER_ABOVE="8", FAKE_BM_HOLD="30", FAKE_BM_K19_HOLD="0")
    assert run(cfg, only=["SRR0000001"]) == 0
    caps = bm_caps(tmp)
    assert caps[0] == 10 and caps[-1] <= 8 and len(caps) >= 2, caps
    probe = json.loads((cfg.logs_dir / "SRR0000001" / "ram_probe.json").read_text())
    assert probe["scale"] > 1.3


def test_late_overrun_goes_to_a_cap_that_fits_in_one_step(tmp):
    # SRR31784488 (12-17): k=19 predicted 27.5 GB at 10 Gbp, then the run went over 46 GB at 10 and again at
    # 8.75 Gbp (70 to 83 minutes each) and fit at 7.75 (45.7 GB). The retry now allows for the peak still to come.
    cfg = capped(tmp, FAKE_BM_SOLID="396719085", FAKE_BM_OOM_ABOVE="7.8")   # the job limit fails the allocation at 46 GB
    assert run(cfg, only=["SRR0000001"]) == 0
    assert bm_caps(tmp) == [10, 7.75]


def test_failed_allocation_counts_as_an_overrun(tmp):
    cfg = capped(tmp, FAKE_BM_OOM_ABOVE="5")
    assert run(cfg, only=["SRR0000001"]) == 0
    assert bm_caps(tmp) == [10, 7.0, 4.9]


def test_gives_up_with_a_clear_message_at_the_minimum_cap(tmp):
    cfg = capped(tmp, FAKE_BM_OOM_ABOVE="1")
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["stages"]["assemble"]["status"] == "failed"
    assert bm_caps(tmp) == [10, 7.0, 4.9, 4.0]
    assert "even at the minimum read cap (4.00 Gbp)" in st["error"]


def test_minimum_cap_run_is_not_stopped_for_complexity(tmp):
    # a very complex sample: still predicted above the target at 4 Gbp. The run at the floor
    # must go ahead under the watchdog, not fail on the prediction alone.
    cfg = capped(tmp, FAKE_BM_SOLID="6000000000", FAKE_BM_OVERSHOOT_BP="66", FAKE_BM_K19_HOLD="5")
    assert run(cfg, only=["SRR0000001"]) == 0
    caps = bm_caps(tmp)
    assert caps[0] == 10 and caps[-1] == 4.0, caps
    f = state(cfg, "SRR0000001")["stages"]["assemble"]["facts"]
    assert f["ram_attempts"][-1]["outcome"] == "ok" and f["predicted_peak_gb"] > 41.4


def test_ordinary_failures_are_not_retried_at_a_lower_cap(tmp):
    cfg = capped(tmp, FAKE_FAIL="bm-graph:1")
    run(cfg, only=["SRR0000001"])
    assert bm_caps(tmp) == [10]
    assert state(cfg, "SRR0000001")["stages"]["assemble"]["status"] == "failed"


def test_guard_off_runs_as_before(tmp):
    cfg = make(tmp, env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_BM_SOLID": "1516517234"},
               run__max_ram_gb=46, run__ram_guard=False)
    assert run(cfg, only=["SRR0000001"]) == 0
    assert bm_caps(tmp) == [10]
    assert "read_cap_gbp" not in state(cfg, "SRR0000001")["stages"]["assemble"]["facts"]


def test_config_checks(tmp):
    with pytest.raises(ConfigError, match="ram_target_fraction"):
        make(tmp, run__max_ram_gb=46, run__ram_target_fraction=1.5)
    with pytest.raises(ConfigError, match="ram_backoff"):
        make(tmp, run__max_ram_gb=46, run__ram_backoff=1)
    assert "read_cap_gbp" in COLUMNS


def test_ram_target_placeholder(tmp):
    cfg = capped(tmp)
    cfg.raw["commands"]["assemble"] = cfg.raw["commands"]["assemble"] + ["--max-ram-gb", "{ram_target_gb}"]
    assert run(cfg, only=["SRR0000001"]) == 0
    args = next(c["args"] for c in calls(tmp) if c["tool"] == "bm-graph")
    assert args[args.index("--max-ram-gb") + 1] == "41.4"
