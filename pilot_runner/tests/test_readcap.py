"""A read cap for each job (readcap.py), and how it meets the global cap and the memory cap."""
import csv
import json
import logging
import math
import threading
from types import SimpleNamespace

import pytest

from conftest import base_config, calls, write_toml
from pilot_runner import ramcap, stages
from pilot_runner.cli import cmd_plan
from pilot_runner.config import ConfigError, load_config
from pilot_runner.jobs import build_jobs, select_jobs
from pilot_runner.readcap import cov_per_gbp, depth_cap_gbp, job_cap
from test_ramcap import bm_caps, capped
from test_runner import make, run, state

RUN = {"cap_gbp": 10.0, "target_cov": 40.0, "depth_min_gbp": 1.0,
       "depth_target_skip_slices": ["E_positive_control"], "job_cap_gbp": {}}

# rank, acc, slice, gbp_total, gbp_used, est_cov_10gbp, genus, cap_gbp column
ROWS = [
    (1, "SRR0000001", "E_positive_control", 4.0, 4.0, 600.0, "Controlla", ""),   # control: never cut
    (2, "SRR0000002", "A_coverage_ready", 40.0, 10.0, 400.5, "Hotspringia", ""),  # 40x in 1 Gbp
    (4, "SRR0000004", "A_coverage_ready", 8.0, 8.0, 75.5, "Midia", ""),          # 40x in 4.24 Gbp
    (5, "SRR0000005", "C_habitat_explore", 30.0, 10.0, 6.0, "Thinia", ""),       # 40x is out of reach
    (6, "SRR0000006", "F_unassigned_eukaryote", 30.0, 10.0, "", "", ""),         # no estimate
]


def shortlist(cfg, rows=ROWS):
    """Replace the test shortlist with one that has the real list's coverage columns."""
    with open(cfg.path("shortlist"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "acc", "slice", "gbp_total", "gbp_used", "est_cov_10gbp", "dominant_genus",
                    "cap_gbp", "librarylayout", "habitat"])
        for r in rows:
            w.writerow(list(r) + ["PAIRED", "pond"])
    return cfg


def jobs_of(cfg):
    return {j.name: j for j in build_jobs(cfg)}


# ------------------------------------------------------------------ the rule

def test_coverage_per_gbp_uses_the_depth_the_estimate_was_made_at():
    assert cov_per_gbp({"est_cov_10gbp": "400.5", "gbp_used": "10.0"}) == pytest.approx(40.05)
    # a run smaller than 10 Gbp: the shortlist's estimate is for the whole run, not for 10 Gbp
    assert cov_per_gbp({"est_cov_10gbp": "1.4", "gbp_used": "8.158", "gbp_total": "8.158"}) == pytest.approx(1.4 / 8.158)
    assert cov_per_gbp({"est_cov_10gbp": "30", "gbp_total": "3"}) == pytest.approx(10.0)      # no gbp_used column
    assert cov_per_gbp({"est_cov_10gbp": "30", "gbp_total": "64"}) == pytest.approx(3.0)
    assert cov_per_gbp({"est_cov_10gbp": "30"}) == pytest.approx(3.0)
    for bad in ({}, {"est_cov_10gbp": ""}, {"est_cov_10gbp": "0.0"}, {"est_cov_10gbp": "n/a"}, {"est_cov_10gbp": "nan"}):
        assert cov_per_gbp(bad) is None


def test_depth_cap_has_a_floor_and_rounds_up_to_a_quarter_gbp():
    assert depth_cap_gbp(40, 40.05, 1.0) == 1.0            # the README's hot spring: 400x at 10 Gbp
    assert depth_cap_gbp(40, 9.44, 1.0) == 4.25            # 94x at 10 Gbp: 4.24 Gbp, rounded up
    assert depth_cap_gbp(40, 20.0, 1.0) == 2.0             # exact multiples stay
    assert depth_cap_gbp(40, 400.0, 0.5) == 0.5
    assert depth_cap_gbp(40, 0.6, 1.0) > 60                # the caller holds it at the global cap


def test_the_first_rule_that_applies_wins():
    row = {"est_cov_10gbp": "400.5", "gbp_used": "10", "dominant_genus": "Cyanidioschyzon"}
    c = job_cap(RUN, "J", row, slice_name="A_coverage_ready")
    assert (c.gbp, c.source) == (1.0, "depth_target") and "Cyanidioschyzon" in c.note and "40x" in c.note
    c = job_cap(RUN, "J", {**row, "cap_gbp": "2.5"}, slice_name="A_coverage_ready")
    assert (c.gbp, c.source) == (2.5, "shortlist")
    c = job_cap({**RUN, "job_cap_gbp": {"J": 3}}, "J", {**row, "cap_gbp": "2.5"})
    assert (c.gbp, c.source) == (3.0, "job_cap_gbp")
    assert job_cap({**RUN, "job_cap_gbp": {"other": 3}}, "J", row).source == "depth_target"


def test_nothing_raises_a_job_above_the_global_cap():
    for c in (job_cap({**RUN, "job_cap_gbp": {"J": 25}}, "J"),
              job_cap(RUN, "J", {"cap_gbp": "12"})):
        assert c.gbp == 10.0 and "held at [run] cap_gbp 10" in c.note
    thin = job_cap(RUN, "J", {"est_cov_10gbp": "6.0", "gbp_used": "10"})
    assert (thin.gbp, thin.source) == (10.0, "global")
    low = job_cap({**RUN, "cap_gbp": 6.25}, "J", {"est_cov_10gbp": "50", "gbp_used": "10"})     # wants 8 Gbp
    assert (low.gbp, low.source) == (6.25, "global")


def test_the_depth_target_leaves_some_jobs_alone():
    row = {"est_cov_10gbp": "400.5", "gbp_used": "10"}
    assert job_cap({**RUN, "target_cov": 0}, "J", row).gbp == 10.0                    # off, the default
    ctrl = job_cap(RUN, "J", row, slice_name="E_positive_control")
    assert (ctrl.gbp, ctrl.source) == (10.0, "global")
    assert job_cap({**RUN, "depth_target_skip_slices": []}, "J", row, slice_name="E_positive_control").gbp == 1.0
    assert job_cap(RUN, "co_set", row, coassembly=True).gbp == 10.0
    none = job_cap(RUN, "J", {"est_cov_10gbp": ""})
    assert none.gbp == 10.0 and "no coverage estimate" in none.note
    assert job_cap(RUN, "J", {"cap_gbp": "0"}).source == "global"                      # an empty or zero column is no cap


# ------------------------------------------------------------------ the job list and the config

def test_default_config_changes_nothing(tmp):
    cfg = shortlist(make(tmp))
    for j in build_jobs(cfg):
        assert j.cap_gbp == 10 and j.info["cap_source"] == "global"


def test_jobs_get_their_own_caps(tmp):
    cfg = shortlist(make(tmp, run__target_cov=40, run__job_cap_gbp={"SRR0000005": 2.5, "co_pond_set": 6},
                         coassembly=[{"name": "pond set", "runs": ["SRR0000004", "SRR0000005", "SRR0000099"]}]))
    j = jobs_of(cfg)
    assert {n: x.cap_gbp for n, x in j.items()} == {
        "SRR0000001": 10, "SRR0000002": 1.0, "SRR0000004": 4.25, "SRR0000005": 2.5, "SRR0000006": 10,
        "co_pond_set": 6}
    assert [r.cap_gbp for r in j["co_pond_set"].runs] == [2.0, 2.0, 2.0]          # shared between its runs
    assert j["SRR0000002"].info["cap_source"] == "depth_target"
    # the download follows the cap: a run that fitted under 10 Gbp is now streamed, and the
    # scratch estimate is for the reads that will be fetched
    assert stages.fetch_mode(cfg, j["SRR0000004"].runs[0]) == "stream"
    assert stages.fetch_mode(cfg, j["SRR0000001"].runs[0]) == "prefetch"
    assert stages.fetch_estimate_gb(cfg, j["SRR0000002"]) == pytest.approx(1.0 * 0.001)


def test_a_cap_column_in_the_shortlist(tmp):
    rows = [r[:7] + (cap,) for r, cap in zip(ROWS, ("", "1.5", "", "20", ""))]
    cfg = shortlist(make(tmp, run__target_cov=40), rows)
    j = jobs_of(cfg)
    assert j["SRR0000002"].cap_gbp == 1.5 and j["SRR0000002"].info["cap_source"] == "shortlist"
    assert j["SRR0000004"].cap_gbp == 4.25                    # an empty cell falls through to the depth target
    assert j["SRR0000005"].cap_gbp == 10                      # 20 is held at the global cap


def test_config_checks(tmp):
    for bad in (dict(run__target_cov=-1), dict(run__target_cov="40"), dict(run__depth_min_gbp=-1),
                dict(run__target_cov=40, run__depth_min_gbp=0), dict(run__depth_target_skip_slices="E"),
                dict(run__job_cap_gbp={"SRR0000001": 0}), dict(run__job_cap_gbp={"SRR0000001": "2"}),
                dict(run__job_cap_gbp=[1])):
        with pytest.raises(ConfigError):
            make(tmp, **bad)
    with pytest.raises(ConfigError, match="SRR9999999"):      # a typo in a job name must not pass silently
        build_jobs(make(tmp, run__job_cap_gbp={"SRR9999999": 2}))


def test_the_table_loads_from_a_toml_file(tmp):
    raw = base_config(tmp)
    raw["run"].update(target_cov=40, job_cap_gbp={"SRR0000002": 1.5})
    write_toml(tmp / "pilot.toml", raw)
    text = (tmp / "pilot.toml").read_text()
    assert "[run.job_cap_gbp]" in text
    cfg = load_config(tmp / "pilot.toml")
    assert jobs_of(cfg)["SRR0000002"].cap_gbp == 1.5
    (tmp / "pilot.toml").write_text(text.replace("[run.job_cap_gbp]", "[run.job_caps]"))
    with pytest.raises(ConfigError, match="unknown setting"):
        load_config(tmp / "pilot.toml")


def test_plan_shows_each_jobs_cap(tmp, capsys):
    cfg = shortlist(make(tmp, run__target_cov=40))
    a = SimpleNamespace(only=None, slice=None, limit=None, no_coassembly=False)
    assert cmd_plan(cfg, a) == 0
    out = capsys.readouterr().out
    assert "2 with a lower cap of their own" in out
    line = [l for l in out.splitlines() if l.startswith("2\tSRR0000002")][0].split("\t")
    assert line[-2] == "1" and "40x of Hotspringia" in line[-1]
    assert [l for l in out.splitlines() if l.startswith("1\tSRR0000001")][0].split("\t")[-2] == "10"
    assert "--max-bases 10000000000" in out                     # commands are shown for the first job, a control


# ------------------------------------------------------------------ the memory model

MODEL = ramcap.RamModel()


def test_model_looks_for_a_cap_up_to_the_jobs_own():
    # count taken at 1 Gbp, job now allowed 10: a simple sample gets all 10 ...
    assert MODEL.cap_for(41.4, 50e6, 1.0, max_gbp=10.0) == 10.0
    # ... a complex one the largest cap that fits, assuming solid k-mers grow with the bases
    fit = MODEL.cap_for(41.4, 240e6, 1.0, max_gbp=10.0)
    assert fit == 3.5 and MODEL.predict(fit, 240e6 * fit) <= 41.4 < MODEL.predict(fit + 0.25, 240e6 * (fit + 0.25))
    # count taken at 10 Gbp, job capped lower: its cap is kept as it is when it fits
    assert MODEL.cap_for(41.4, 605_848_038, 10.0, max_gbp=5.13) == 5.13
    assert MODEL.cap_for(41.4, 1_516_517_234, 10.0, max_gbp=8.0) == 5.25       # the biocrust (model refitted 2026-12-15)
    # without max_gbp nothing changed
    assert MODEL.cap_for(41.4, 1_516_517_234, 10.0) == 5.25
    assert MODEL.cap_for(41.4, 605_848_038, 10.0) == 10.0
    assert MODEL.solid_at(1e9, 10, 5) == pytest.approx(1e9 * 0.5 ** 0.95)
    assert MODEL.solid_at(1e9, 5, 10) == pytest.approx(2e9)


# ------------------------------------------------------------------ end to end with the fake tools

def test_depth_target_cuts_the_download_and_the_assembly(tmp):
    cfg = shortlist(capped(tmp))
    cfg.run["target_cov"] = 40
    assert run(cfg, only=["SRR0000002"]) == 0
    st = state(cfg, "SRR0000002")
    assert st["status"] == "done"
    f = st["stages"]["fetch"]["facts"]["runs"][0]
    assert f["mode"] == "stream" and f["cap_gbp"] == 1.0 and f["max_spots"] == math.ceil(1e9 / 300)
    stream = [c for c in calls(tmp) if c["tool"] == "fastq-dump" and "-Z" not in c["args"]]
    assert stream[0]["args"][1] == str(math.ceil(1e9 / 300))
    assert bm_caps(tmp) == [1.0]
    a = st["stages"]["assemble"]["facts"]
    assert a["read_cap_gbp"] == 1.0 and a["full_cap_gbp"] == 1.0
    assert a["job_cap_source"] == "depth_target" and "Hotspringia" in a["job_cap_note"]
    assert "ram_attempts" not in a                               # the memory cap had nothing to do
    summary = (cfg.data / "pilot_summary.tsv").read_text().splitlines()
    rows = [dict(zip(summary[0].split("\t"), l.split("\t"))) for l in summary[1:]]
    assert [float(x["read_cap_gbp"]) for x in rows if x["job"] == "SRR0000002"] == [1.0]


def test_a_job_at_the_global_cap_reports_nothing_new(tmp):
    cfg = shortlist(capped(tmp))
    cfg.run["target_cov"] = 40
    assert run(cfg, only=["SRR0000001"]) == 0                    # the control: skipped by the depth target
    assert bm_caps(tmp) == [10.0]
    a = state(cfg, "SRR0000001")["stages"]["assemble"]["facts"]
    assert a["read_cap_gbp"] == 10 and "job_cap_source" not in a


def test_job_cap_without_the_memory_guard(tmp):
    cfg = shortlist(make(tmp, run__job_cap_gbp={"SRR0000004": 1.5}))        # max_ram_gb = 0 in the test config
    assert run(cfg, only=["SRR0000004"]) == 0
    assert bm_caps(tmp) == [1.5]
    st = state(cfg, "SRR0000004")["stages"]
    assert st["fetch"]["facts"]["runs"][0]["mode"] == "stream"   # 8 Gbp run, 1.5 Gbp wanted: not prefetched whole
    a = st["assemble"]["facts"]
    assert a["read_cap_gbp"] == 1.5 and a["job_cap_source"] == "job_cap_gbp"


def test_a_cached_sra_file_is_not_downloaded_again(tmp):
    # the run was prefetched whole at the 10 Gbp cap; given a 1.5 Gbp cap it would now be
    # streamed, which would download it a second time
    cfg = shortlist(make(tmp, run__job_cap_gbp={"SRR0000004": 1.5}))
    job = jobs_of(cfg)["SRR0000004"]
    assert stages.fetch_mode(cfg, job.runs[0], alone=True) == "stream"
    sra = cfg.sra_cache / "SRR0000004" / "SRR0000004.sra"
    sra.parent.mkdir(parents=True)
    sra.write_text("SRA SRR0000004\n")
    assert stages.fetch_mode(cfg, job.runs[0], alone=True) == "prefetch"
    assert stages.fetch_mode(cfg, job.runs[0]) == "stream"                      # as a co-assembly member: cut to its share
    assert stages.fetch_estimate_gb(cfg, job) == pytest.approx(8.0 * 0.001)     # the whole run is converted
    assert run(cfg, only=["SRR0000004"]) == 0
    tools = [c["tool"] for c in calls(tmp)]
    assert "prefetch" not in tools and "fastq-dump" not in tools and tools.count("fasterq-dump") == 1
    assert bm_caps(tmp) == [1.5]


def test_memory_floor_does_not_raise_a_low_job_cap(tmp):
    # as complex as the biocrust, but capped at 1 Gbp: min_cap_gbp (4) must not lift it, and a
    # high k=19 count cannot restart it, because there is no lower cap to go to
    cfg = shortlist(capped(tmp, FAKE_BM_SOLID="9e9"))
    cfg.run["target_cov"] = 40
    assert run(cfg, only=["SRR0000002"]) == 0
    assert bm_caps(tmp) == [1.0]
    a = state(cfg, "SRR0000002")["stages"]["assemble"]["facts"]
    assert a["read_cap_gbp"] == 1.0 and a["predicted_peak_gb"] > 41.4      # predicted over, run under the watchdog


def test_memory_cap_still_lowers_a_job_cap_that_does_not_fit(tmp):
    cfg = shortlist(capped(tmp, FAKE_BM_SOLID="1516517234", FAKE_BM_HOLD="30"))
    cfg.run["job_cap_gbp"] = {"SRR0000002": 8}
    assert run(cfg, only=["SRR0000002"]) == 0
    caps = bm_caps(tmp)
    assert caps[0] == 8 and len(caps) == 2 and 4.0 <= caps[1] <= 7.0, caps
    a = state(cfg, "SRR0000002")["stages"]["assemble"]["facts"]
    assert a["full_cap_gbp"] == 8 and a["read_cap_gbp"] == caps[1]
    assert [x["outcome"] for x in a["ram_attempts"]] == ["complexity", "ok"]
    assert a["job_cap_source"] == "job_cap_gbp" and "k=19 solid k-mers" in a["cap_reason"]


def test_a_count_from_a_lower_cap_does_not_hold_a_raised_job_down(tmp):
    # first run at 1 Gbp saved its k=19 count; the job is then given the full 10 Gbp. Before this
    # patch the saved count's own depth was the ceiling, and the job would have run at min_cap_gbp.
    cfg = shortlist(capped(tmp))
    p = ramcap.probe_path(cfg.logs_dir, "SRR0000002")
    ramcap.save_probe(p, {"solid_k19": 50_000_000, "at_gbp": 1.0, "scale": 1.0})
    assert run(cfg, only=["SRR0000002"]) == 0
    assert bm_caps(tmp) == [10.0]
    assert "cap_reason" not in state(cfg, "SRR0000002")["stages"]["assemble"]["facts"]


def test_a_complex_count_from_a_lower_cap_starts_the_raised_job_where_it_fits(tmp):
    cfg = shortlist(capped(tmp))
    p = ramcap.probe_path(cfg.logs_dir, "SRR0000002")
    # 200 million at 1 Gbp (240 million before the 2026-12-15 refit, which now fits only below min_cap_gbp)
    ramcap.save_probe(p, {"solid_k19": 200_000_000, "at_gbp": 1.0, "scale": 1.0})
    assert run(cfg, only=["SRR0000002"]) == 0
    assert bm_caps(tmp) == [4.25]
    a = state(cfg, "SRR0000002")["stages"]["assemble"]["facts"]
    assert a["cap_reason"] == "complexity known from an earlier attempt" and a["full_cap_gbp"] == 10


def test_warns_when_the_reads_on_disk_are_for_a_lower_cap(tmp, caplog):
    cfg = shortlist(make(tmp))
    job = select_jobs(build_jobs(cfg), cfg, only=["SRR0000002"])[0]
    ctx = stages.Context(cfg, job, threading.Event(), threading.Event())
    with caplog.at_level(logging.WARNING, logger="pilot_runner"):
        assert stages._job_cap_facts(ctx, [{"acc": "SRR0000002", "mode": "stream", "cap_gbp": 1.0}]) == {}
    assert "downloaded for a cap of 1.00 Gbp" in caplog.text and "reset --from fetch" in caplog.text
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="pilot_runner"):
        stages._job_cap_facts(ctx, [{"acc": "SRR0000002", "mode": "stream", "cap_gbp": 10.0}])
        stages._job_cap_facts(ctx, [{"acc": "SRR0000002", "mode": "prefetch", "cap_gbp": 4.0}])   # the whole run is there
    assert "downloaded for a cap" not in caplog.text


def test_real_shortlist_rows(tmp):
    """The depth target on the first rows of the real shortlist, when it is next to the repo."""
    from pathlib import Path
    sl = Path(__file__).resolve().parents[2] / "research" / "pilot-shortlist" / "algae_pilot_shortlist.csv"
    if not sl.is_file():
        pytest.skip("the shortlist is not next to pilot_runner")
    cfg = make(tmp, run__target_cov=40)
    cfg.paths["shortlist"] = str(sl)
    j = jobs_of(cfg)
    assert j["SRR29605924"].cap_gbp == 1.0          # Yellowstone hot spring, 400x at 10 Gbp
    assert j["SRR29605852"].cap_gbp == 4.25         # 94x at 10 Gbp
    controls = [x for x in j.values() if x.slice.startswith("E")]
    assert controls and all(x.cap_gbp == 10 for x in controls)
    assert all(0 < x.cap_gbp <= 10 for x in j.values())
