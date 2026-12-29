"""[run] adapter_trim: fastp at the end of the fetch step (lane 5 trial, 2026-12-22)."""
import pytest

from conftest import base_config, calls
from pilot_runner import stages
from pilot_runner.config import ConfigError, config_from_dict
from pilot_runner.jobs import build_jobs, select_jobs
from pilot_runner.runner import Runner
from pilot_runner.state import StateStore



@pytest.fixture(autouse=True)
def network_ok(monkeypatch):
    monkeypatch.setattr(stages, "network_up", lambda hosts: True)


def make(tmp, trim):
    raw = base_config(tmp)
    raw["run"]["adapter_trim"] = trim
    fake = raw["commands"]["prefetch"][:2]          # ["{python}", fake_tool.py]
    raw["commands"]["trim"] = fake + ["fastp", "-i", "{r1}", "-I", "{r2}", "-o", "{o1}", "-O", "{o2}",
                                      "-w", "{trim_threads}", "-j", "{json}", "-h", "{html}"]
    return config_from_dict(raw)


def run(cfg, only):
    jobs = build_jobs(cfg)
    return Runner(cfg, select_jobs(jobs, cfg, only=only), all_jobs=jobs).run()


def test_off_by_default(tmp):
    cfg = config_from_dict(base_config(tmp))
    assert cfg.run["adapter_trim"] is False
    assert run(cfg, ["SRR0000001"]) == 0
    assert not [c for c in calls(tmp) if c["tool"] == "fastp"]
    facts = StateStore(cfg.state_dir).load("SRR0000001")["stages"]["fetch"]["facts"]["runs"][0]
    assert "trim" not in facts


def test_trimmed_reads_reach_the_assembler(tmp):
    cfg = make(tmp, True)
    assert run(cfg, ["SRR0000001"]) == 0
    st = StateStore(cfg.state_dir).load("SRR0000001")
    assert st["status"] == "done"
    facts = st["stages"]["fetch"]["facts"]["runs"][0]
    # the fake fastp cuts 10 bases from each of 20 + 20 reads of 150 bp
    assert facts["trim"] == "fastp"
    assert facts["trim_reads_with_adapter"] == 40
    assert facts["trim_adapter_bases"] == 400
    assert facts["trim_bases_before"] - facts["trim_bases_after"] == 400
    assert facts["trim_reads_dropped"] == 0
    fastp = [c for c in calls(tmp) if c["tool"] == "fastp"]
    assert len(fastp) == 1
    a = fastp[0]["args"]
    assert a[a.index("-i") + 1].endswith("SRR0000001_1.fastq") and a[a.index("-o") + 1].endswith("SRR0000001_1.trim.fastq")
    # the assembler is called on the raw files' names, which now hold the trimmed reads
    bm = [c for c in calls(tmp) if c["tool"] == "bm-graph"][0]["args"]
    pairs = bm[bm.index("--pairs") + 1]
    assert pairs.endswith("SRR0000001_1.fastq," + str(cfg.work / "SRR0000001" / "fetch" / "SRR0000001_2.fastq"))


def test_trim_failure_fails_the_fetch_step(tmp, monkeypatch):
    cfg = make(tmp, True)
    monkeypatch.setenv("FAKE_FAIL", "fastp:5")
    run(cfg, ["SRR0000001"])
    st = StateStore(cfg.state_dir).load("SRR0000001")
    assert st["status"] == "failed" and st["stages"]["fetch"]["status"] == "failed"
    assert "adapter trimming" in st["stages"]["fetch"]["error"]
    assert not [c for c in calls(tmp) if c["tool"] == "bm-graph"]


def test_a_trimmed_file_held_open_for_a_moment_does_not_fail_the_step(tmp, monkeypatch):
    """Windows: an antivirus scan of a file just written refuses the rename for a moment."""
    import os
    real, refused = os.replace, []

    def replace(src, dst, **kw):
        if str(src).endswith("_2.trim.fastq") and len(refused) < 2:
            refused.append(str(src))
            raise PermissionError(13, "the file is in use", str(src))
        return real(src, dst, **kw)
    monkeypatch.setattr(os, "replace", replace)
    monkeypatch.setattr(type(tmp), "replace", lambda self, dst: replace(self, dst))    # Path.replace before 3.13 too
    monkeypatch.setattr("pilot_runner.system.time.sleep", lambda s: None)
    cfg = make(tmp, True)
    assert run(cfg, ["SRR0000001"]) == 0
    assert len(refused) == 2
    facts = StateStore(cfg.state_dir).load("SRR0000001")["stages"]["fetch"]["facts"]["runs"][0]
    assert facts["trim"] == "fastp"


def test_bad_setting_is_refused(tmp):
    raw = base_config(tmp)
    raw["run"]["adapter_trim"] = "yes"
    with pytest.raises(ConfigError, match="adapter_trim"):
        config_from_dict(raw)


def test_cutadapt_report_is_read():
    # trimmed from a real cutadapt 5.2 --json report (10,000 SRR31784488 pairs, Nextera + TruSeq)
    rep = {"tag": "Cutadapt report",
           "read_counts": {"input": 10000, "output": 10000, "read1_with_adapter": 4198,
                           "read2_with_adapter": 4183},
           "basepair_counts": {"input": 3020000, "output": 2576418}}
    f = stages.trim_report_facts(rep)
    assert f == {"trim": "cutadapt", "trim_reads_with_adapter": 8381, "trim_adapter_bases": 443582,
                 "trim_bases_before": 3020000, "trim_bases_after": 2576418, "trim_reads_dropped": 0}


def test_unknown_report_is_refused():
    with pytest.raises(KeyError):
        stages.trim_report_facts({"something": 1})


cutadapt_missing = __import__("importlib").util.find_spec("cutadapt") is None


@pytest.mark.skipif(cutadapt_missing, reason="cutadapt is not installed")
def test_real_cutadapt_through_the_runner(tmp):
    cfg = make(tmp, True)
    cfg.raw["commands"]["trim"] = ["{python}", "-m", "cutadapt", "-j", "1",
                                   "-a", "CTGTCTCTTATACACATCT", "-A", "CTGTCTCTTATACACATCT", "-m", "15",
                                   "--json", "{json}", "-o", "{o1}", "-p", "{o2}", "{r1}", "{r2}"]
    assert run(cfg, ["SRR0000001"]) == 0
    facts = StateStore(cfg.state_dir).load("SRR0000001")["stages"]["fetch"]["facts"]["runs"][0]
    assert facts["trim"] == "cutadapt" and facts["trim_bases_before"] == facts["trim_bases_after"] > 0


# ---- per-job switch: adapter_trim = "auto" and adapter_trim_jobs (added for the PC install, 2026-12-22)

def fetch_facts(cfg, job="SRR0000001"):
    return StateStore(cfg.state_dir).load(job)["stages"]["fetch"]["facts"]["runs"][0]


def test_auto_trims_when_the_check_removes_enough(tmp):
    cfg = make(tmp, "auto")                       # the fake fastp removes 10 of 150 bases: 6.67 %
    assert run(cfg, ["SRR0000001"]) == 0
    f = fetch_facts(cfg)
    assert f["adapter_check"] == "trim" and f["adapter_check_pct"] == pytest.approx(6.67, abs=0.01)
    assert f["adapter_check_pairs"] == 20 and f["trim"] == "fastp"
    fastp = [c for c in calls(tmp) if c["tool"] == "fastp"]
    assert len(fastp) == 2                        # the check, then the full run
    assert "adapter_check" in fastp[0]["args"][fastp[0]["args"].index("-i") + 1]
    assert not (cfg.work / "SRR0000001" / "fetch" / "adapter_check").exists()


def test_auto_leaves_clean_reads_alone(tmp):
    cfg0 = make(tmp, "auto")
    cfg0.raw["run"]["adapter_trim_min_pct"] = 10.0
    cfg = config_from_dict(cfg0.raw)
    assert run(cfg, ["SRR0000001"]) == 0
    f = fetch_facts(cfg)
    assert f["adapter_check"] == "no trim" and "trim" not in f
    assert len([c for c in calls(tmp) if c["tool"] == "fastp"]) == 1


def test_named_jobs_are_always_trimmed(tmp):
    cfg0 = make(tmp, False)
    cfg0.raw["run"]["adapter_trim_jobs"] = ["SRR0000001"]
    cfg = config_from_dict(cfg0.raw)
    assert run(cfg, ["SRR0000001"]) == 0
    f = fetch_facts(cfg)
    assert f["trim"] == "fastp" and "adapter_check" not in f


def test_unknown_named_job_is_refused(tmp):
    cfg0 = make(tmp, False)
    cfg0.raw["run"]["adapter_trim_jobs"] = ["SRR9999999"]
    cfg = config_from_dict(cfg0.raw)
    with pytest.raises(ConfigError, match="adapter_trim_jobs"):
        build_jobs(cfg)


@pytest.mark.parametrize("key,value", [("adapter_trim", "sometimes"), ("adapter_trim_jobs", "SRR0000001"),
                                       ("adapter_check_pairs", 10), ("adapter_trim_min_pct", 100),
                                       ("adapter_trim_min_pct", True)])
def test_bad_per_job_settings_are_refused(tmp, key, value):
    raw = make(tmp, False).raw
    raw["run"][key] = value
    with pytest.raises(ConfigError, match=key):
        config_from_dict(raw)


def test_auto_needs_a_trim_command(tmp):
    raw = base_config(tmp)
    raw["run"]["adapter_trim"] = "auto"
    raw["commands"]["trim"] = []
    with pytest.raises(ConfigError, match="commands.trim"):
        config_from_dict(raw)


@pytest.mark.skipif(cutadapt_missing, reason="cutadapt is not installed")
def test_real_cutadapt_auto_check(tmp):
    cfg = make(tmp, "auto")
    cfg.raw["commands"]["trim"] = ["{python}", "-m", "cutadapt", "-j", "1",
                                   "-a", "CTGTCTCTTATACACATCT", "-A", "CTGTCTCTTATACACATCT", "-m", "15",
                                   "--json", "{json}", "-o", "{o1}", "-p", "{o2}", "{r1}", "{r2}"]
    assert run(cfg, ["SRR0000001"]) == 0
    f = fetch_facts(cfg)                          # the fake reads hold no adapter
    assert f["adapter_check"] == "no trim" and f["adapter_check_pct"] == 0 and "trim" not in f
