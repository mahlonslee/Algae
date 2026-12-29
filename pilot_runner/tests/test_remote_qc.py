"""[qc] remote = true: the PC writes a request package, a cloud session returns a result package,
and the runner finishes the job when it is back. The cloud side is the real cloud_qc module,
run with the fake tools."""
import json
import os
import sys
import tarfile
from pathlib import Path

import pytest

from conftest import FAKE, PKGS, base_config
from pilot_runner import cloud_qc, remote_qc, stages
from pilot_runner.config import ConfigError, config_from_dict
from pilot_runner.jobs import build_jobs, select_jobs
from pilot_runner.runner import Runner
from pilot_runner.state import StateStore


def make(tmp, **over):
    raw = base_config(tmp)
    raw["qc"].update(remote=True, remote_outbox=str(tmp / "outbox"), remote_inbox=str(tmp / "inbox"))
    for key, val in over.items():
        sec, _, name = key.partition("__")
        raw.setdefault(sec, {})[name] = val
    return config_from_dict(raw)


def run(cfg, only=None, **kw):
    jobs = build_jobs(cfg)
    sel = select_jobs(jobs, cfg, only=only)
    return Runner(cfg, sel, all_jobs=jobs, **kw).run()


def state(cfg, job):
    return StateStore(cfg.state_dir).load(job)


@pytest.fixture(autouse=True)
def network_ok(monkeypatch):
    monkeypatch.setattr(stages, "network_up", lambda hosts: True)


def cloud(tmp, job, monkeypatch, *, extra=()):
    """What a cloud session does: run cloud_qc on the request, writing to the inbox."""
    monkeypatch.setenv("PYTHONPATH", PKGS)
    monkeypatch.setenv("FAKE_STATE", str(tmp / "fake_state"))
    req = tmp / "outbox" / f"{job}.qcreq.tar.gz"
    assert req.is_file()
    return cloud_qc.main(["--request", str(req), "--inbox", str(tmp / "inbox"), "--work", str(tmp / "cloud" / job),
                          "--diamond", sys.executable, "--diamond-db", str(tmp / "refs"),
                          "--taxdump", str(tmp / "taxdump"), "--threads", "1", *extra])


def test_qc_waits_for_the_cloud_then_finishes(tmp, monkeypatch):
    cfg = make(tmp)
    assert run(cfg, only=["SRR0000001"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["stages"]["qc"]["status"] == "remote" and st["stages"]["qc"]["attempts"] == 0
    assert st["stages"]["place"]["status"] == "pending" and st["status"] == "pending"
    assert any("cloud QC request" in h for h in st["history"])
    spec = json.loads((tmp / "outbox" / "SRR0000001.qcreq.json").read_text())
    assert spec["candidates"] == ["bin.1.fa", "bin.2.fa"] and spec["organelle_files"] == ["ns1circ0001.fa"]
    with tarfile.open(tmp / "outbox" / "SRR0000001.qcreq.tar.gz") as tar:
        names = tar.getnames()
    assert "bins/bin.1.fa" in names and "organelle_candidates/ns1circ0001.fa" in names and "job.json" in names
    assert "contig_depth.tsv" in names
    assert (cfg.work / "SRR0000001" / "bin").is_dir(), "scratch is kept while the cloud works"

    # a second run before the result is back does nothing to the job
    assert run(cfg, only=["SRR0000001"]) == 0
    assert state(cfg, "SRR0000001")["stages"]["qc"]["status"] == "remote"

    assert cloud(tmp, "SRR0000001", monkeypatch) == 0
    res = json.loads((tmp / "inbox" / "SRR0000001.qcres.json").read_text())
    assert res["status"] == "ok" and res["request_id"] == spec["request_id"]
    assert run(cfg, only=["SRR0000001"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done", st
    qc = st["stages"]["qc"]
    assert qc["attempts"] == 1 and qc["facts"]["tiers"] == {"HQ": 1, "rejected": 1}
    assert qc["facts"]["pass"] == ["bin.1"] and qc["facts"]["organelles"] == {"plastid": 1}
    assert qc["facts"]["remote"]["request_id"] == spec["request_id"]
    out = cfg.results_dir / "SRR0000001" / "qc"
    for f in ("diamond.tsv", "euk_qc/summary.tsv", "organelles/organelles.tsv", "cloud_qc.log"):
        assert (out / f).is_file(), f
    assert (cfg.results_dir / "SRR0000001" / "placement" / "bins.tsv").is_file()
    assert not list((tmp / "outbox").glob("*.qcreq.*")) and not list((tmp / "inbox").glob("*.qcres.*"))
    assert len(list((tmp / "outbox" / "taken").iterdir())) == 4


def _busy_moves(monkeypatch, times):
    """shutil.move as on Windows when something else holds the file: the first `times` tries
    for each file fail with PermissionError. Returns the list of failed tries."""
    refused, real = [], remote_qc.shutil.move

    def move(src, dst, *a, **kw):
        if sum(1 for r in refused if r == src) < times:
            refused.append(src)
            raise PermissionError(13, "The process cannot access the file because it is being used "
                                      "by another process", src)
        return real(src, dst, *a, **kw)
    monkeypatch.setattr(remote_qc.shutil, "move", move)
    monkeypatch.setattr(remote_qc.time, "sleep", lambda s: None)
    return refused


def test_a_result_file_in_use_for_a_moment_does_not_fail_the_job(tmp, monkeypatch):
    """Windows: antivirus or a copy tool can hold a just-arrived package briefly. Filing it under
    outbox/taken is tried again, and the job finishes on its good result."""
    cfg = make(tmp)
    assert run(cfg, only=["SRR0000001"]) == 0
    assert cloud(tmp, "SRR0000001", monkeypatch) == 0
    refused = _busy_moves(monkeypatch, times=3)
    assert run(cfg, only=["SRR0000001"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done" and st["stages"]["qc"]["attempts"] == 1, st
    assert len(refused) == 4 * 3                                # each of the four files, three times
    assert not list((tmp / "outbox").glob("*.qcreq.*")) and not list((tmp / "inbox").glob("*.qcres.*"))
    assert len(list((tmp / "outbox" / "taken").iterdir())) == 4


def test_a_result_file_that_stays_in_use_fails_the_step_after_a_bounded_wait(tmp, monkeypatch):
    cfg = make(tmp)
    assert run(cfg, only=["SRR0000001"]) == 0
    assert cloud(tmp, "SRR0000001", monkeypatch) == 0
    refused = _busy_moves(monkeypatch, times=10 ** 6)
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "PermissionError" in st["error"], st
    assert len(refused) == remote_qc.BUSY_TRIES                 # it gave up, and did not hang
    assert (tmp / "inbox" / "SRR0000001.qcres.json").is_file()  # nothing was lost


def test_cloud_runs_the_pcs_euk_qc_arguments(tmp, monkeypatch):
    """euk_qc run gets the same flags, in the same order, as a local run (paths aside)."""
    (tmp / "local").mkdir()
    local = make(tmp / "local", qc__remote=False)
    assert run(local, only=["SRR0000001"]) == 0
    want = json.loads((local.results_dir / "SRR0000001" / "qc" / "euk_qc" / "argv.json").read_text())
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    cloud(tmp, "SRR0000001", monkeypatch)
    run(cfg, only=["SRR0000001"])
    got = json.loads((cfg.results_dir / "SRR0000001" / "qc" / "euk_qc" / "argv.json").read_text())
    assert [a for a in got if a.startswith("--")] == [a for a in want if a.startswith("--")]


def test_cloud_skips_the_launcher_the_pc_starts_diamond_with(tmp, monkeypatch):
    """On the PC a wrapper (resman) starts DIAMOND: [python, resman.py, run, ..., --, {diamond}, blastx, ...]."""
    direct = base_config(tmp)["commands"]["diamond"]
    cfg = make(tmp, commands__diamond=[direct[0], "resman.py", "run", "--threads", "{threads}", "--",
                                       "{diamond}", *direct[1:]])
    run(cfg, only=["SRR0000001"])
    assert cloud(tmp, "SRR0000001", monkeypatch) == 0
    assert run(cfg, only=["SRR0000001"]) == 0
    assert state(cfg, "SRR0000001")["status"] == "done"


def test_next_job_assembles_while_the_cloud_works(tmp, monkeypatch):
    cfg = make(tmp)
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    for job in ("SRR0000001", "SRR0000004"):
        assert state(cfg, job)["stages"]["bin"]["status"] == "done"
        assert state(cfg, job)["stages"]["qc"]["status"] == "remote"
    cloud(tmp, "SRR0000004", monkeypatch)
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    assert state(cfg, "SRR0000004")["status"] == "done"
    assert state(cfg, "SRR0000001")["stages"]["qc"]["status"] == "remote"


def test_result_is_taken_in_after_a_later_job(tmp, monkeypatch):
    """A result that comes back while later jobs run is taken in after the next job finishes."""
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    cloud(tmp, "SRR0000001", monkeypatch)
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0
    assert state(cfg, "SRR0000001")["status"] == "done"


def test_damaged_result_fails_the_step(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    cloud(tmp, "SRR0000001", monkeypatch)
    with open(tmp / "inbox" / "SRR0000001.qcres.tar.gz", "ab") as fh:
        fh.write(b"x")
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "sha256" in st["error"]
    assert (tmp / "inbox" / "SRR0000001.qcres.tar.gz").exists(), "kept so it can be copied again"


def test_failed_cloud_run_fails_the_step_and_retry_asks_again(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    first = json.loads((tmp / "outbox" / "SRR0000001.qcreq.json").read_text())["request_id"]
    # the cloud's taxdump is not the PC's: cloud_qc refuses, and says so in the result
    (tmp / "cloud_taxdump").mkdir()
    (tmp / "cloud_taxdump" / "nodes.dmp").write_text("other")
    monkeypatch.setenv("PYTHONPATH", PKGS)
    monkeypatch.setenv("FAKE_STATE", str(tmp / "fake_state"))
    assert cloud_qc.main(["--request", str(tmp / "outbox" / "SRR0000001.qcreq.tar.gz"),
                          "--inbox", str(tmp / "inbox"), "--work", str(tmp / "cloud" / "x"),
                          "--diamond", sys.executable, "--diamond-db", str(tmp / "refs"),
                          "--taxdump", str(tmp / "cloud_taxdump")]) == 1
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "not the PC's" in st["error"]
    run(cfg, only=["SRR0000001"], retry_failed=True)
    st = state(cfg, "SRR0000001")
    assert st["stages"]["qc"]["status"] == "remote"
    again = json.loads((tmp / "outbox" / "SRR0000001.qcreq.json").read_text())["request_id"]
    assert again != first


def test_stale_result_is_ignored(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    cloud(tmp, "SRR0000001", monkeypatch)
    res = tmp / "inbox" / "SRR0000001.qcres.json"
    d = json.loads(res.read_text())
    d["request_id"] = "SRR0000001-old"
    res.write_text(json.dumps(d))
    run(cfg, only=["SRR0000001"])
    assert state(cfg, "SRR0000001")["stages"]["qc"]["status"] == "remote"


def test_remote_needs_folders():
    raw = {"paths": {"shortlist": "x", "work": "w", "data": "d"},
           "commands": {k: ["x"] for k in ("prefetch", "fasterq_dump", "probe", "stream", "assemble", "bin")},
           "qc": {"remote": True}}
    with pytest.raises(ConfigError, match="remote_outbox"):
        config_from_dict(raw)


def test_tiara_with_remote_fails_clearly(tmp):
    cfg = make(tmp, commands__tiara=["{python}", FAKE, "tiara", "-i", "{query}", "-o", "{out}"])
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "Tiara" in st["error"]


def test_local_qc_is_unchanged_by_default(tmp):
    raw = base_config(tmp)
    cfg = config_from_dict(raw)
    assert cfg.raw["qc"]["remote"] is False
    assert run(cfg, only=["SRR0000001"]) == 0
    assert state(cfg, "SRR0000001")["status"] == "done"
    assert not (tmp / "outbox").exists()


def test_lineage_names_from_markers_command():
    cmd = ["{python}", "-m", "euk_qc", "scan-markers", "--bins", "{bins_dir}", "--lineage",
           "D:\\busco\\x_chlorophyta\\chlorophyta_odb12.2", "D:\\busco\\x_rhodophyta\\rhodophyta_odb12.2",
           "--threads", "4"]
    assert remote_qc._lineage_names(cmd) == ["chlorophyta_odb12.2", "rhodophyta_odb12.2"]


def test_split_result_is_joined_and_taken(tmp, monkeypatch):
    """A big result comes in parts; the PC checks each, joins them and clears the parts folder."""
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    monkeypatch.setattr(cloud_qc, "PART_UNIT", 1000)     # --part-mb 1 = 1,000 bytes here
    assert cloud(tmp, "SRR0000001", monkeypatch, extra=["--part-mb", "1"]) == 0
    res = json.loads((tmp / "inbox" / "SRR0000001.qcres.json").read_text())
    assert len(res["parts"]) >= 2 and not (tmp / "inbox" / "SRR0000001.qcres.tar.gz").exists()
    assert all(p["bytes"] <= 1000 for p in res["parts"])
    assert remote_qc.result_ready(cfg, "SRR0000001")
    assert run(cfg, only=["SRR0000001"]) == 0
    st = state(cfg, "SRR0000001")
    assert st["status"] == "done", st
    assert st["stages"]["qc"]["facts"]["tiers"] == {"HQ": 1, "rejected": 1}
    assert not (tmp / "inbox" / "SRR0000001.qcres.parts").exists()
    assert len(list((tmp / "outbox" / "taken").iterdir())) == 4


def test_small_result_is_not_split(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    assert cloud(tmp, "SRR0000001", monkeypatch, extra=["--part-mb", "24"]) == 0
    res = json.loads((tmp / "inbox" / "SRR0000001.qcres.json").read_text())
    assert "parts" not in res and (tmp / "inbox" / "SRR0000001.qcres.tar.gz").is_file()


def test_missing_part_waits(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    cloud(tmp, "SRR0000001", monkeypatch)
    tar = tmp / "inbox" / "SRR0000001.qcres.tar.gz"
    res = json.loads((tmp / "inbox" / "SRR0000001.qcres.json").read_text())
    res["parts"] = cloud_qc._split(tar, tmp / "inbox" / "SRR0000001.qcres.parts", max(1, tar.stat().st_size // 2))
    (tmp / "inbox" / "SRR0000001.qcres.json").write_text(json.dumps(res))
    last = tmp / "inbox" / "SRR0000001.qcres.parts" / res["parts"][-1]["name"]
    data = last.read_bytes()
    last.unlink()
    assert not remote_qc.result_ready(cfg, "SRR0000001")
    run(cfg, only=["SRR0000001"])
    assert state(cfg, "SRR0000001")["stages"]["qc"]["status"] == "remote"
    last.write_bytes(data[:-1])               # still copying: wrong size, still waits
    assert not remote_qc.result_ready(cfg, "SRR0000001")
    last.write_bytes(data)
    assert run(cfg, only=["SRR0000001"]) == 0
    assert state(cfg, "SRR0000001")["status"] == "done"


def test_damaged_part_fails_the_step(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    cloud(tmp, "SRR0000001", monkeypatch)
    tar = tmp / "inbox" / "SRR0000001.qcres.tar.gz"
    res = json.loads((tmp / "inbox" / "SRR0000001.qcres.json").read_text())
    res["parts"] = cloud_qc._split(tar, tmp / "inbox" / "SRR0000001.qcres.parts", max(1, tar.stat().st_size // 2))
    (tmp / "inbox" / "SRR0000001.qcres.json").write_text(json.dumps(res))
    first = tmp / "inbox" / "SRR0000001.qcres.parts" / res["parts"][0]["name"]
    b = bytearray(first.read_bytes()); b[10] ^= 0xFF; first.write_bytes(bytes(b))
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed" and "part" in st["error"], st["error"]
    assert not tar.exists() and first.exists(), "parts kept so the bad one can be copied again"
    assert not list((tmp / "inbox").glob("*.joining"))



FAKE_COMPLEASM = """import sys, pathlib
a = sys.argv[1:]
assert a[0] == "run" and pathlib.Path(a[a.index("-a") + 1]).is_file()
lin = a[a.index("-l") + 1]
assert (pathlib.Path(a[a.index("-L") + 1]) / lin).is_dir()
out = pathlib.Path(a[a.index("-o") + 1]) / lin.split(".")[0]
out.mkdir(parents=True)
(out / "full_table.tsv").write_text("# Busco id\\tStatus\\n1at2759\\tSingle\\n")
"""
FAKE_EUKCC = """import sys, pathlib
a = sys.argv[1:]
assert a[0] == "folder" and pathlib.Path(a[a.index("--db") + 1]).is_dir()
out = pathlib.Path(a[a.index("--out") + 1]); out.mkdir(parents=True)
assert "--no_merge" in a
suf = ".fa"
rows = ["bin\\tcompleteness\\tcontamination\\tncbi_lng\\tncbi_lng_names"]
rows += [f"{p.name}\\t90.0\\t1.0\\t2759\\tEukaryota" for p in sorted(pathlib.Path(a[-1]).glob("*" + suf))]
(out / "eukcc.tsv").write_text("\\n".join(rows) + "\\n")
"""


def _scripts(tmp):
    tools = tmp / "euktools"
    tools.mkdir(exist_ok=True)
    (tools / "compleasm.py").write_text(FAKE_COMPLEASM)
    (tools / "eukcc.py").write_text(FAKE_EUKCC)
    (tmp / "busco_lib" / "eukaryota_odb12.2").mkdir(parents=True, exist_ok=True)
    (tmp / "eukcc_db").mkdir(exist_ok=True)
    return tools


@pytest.fixture
def score_settings(monkeypatch):
    """The settings the field-standards change adds to pilot_runner's config."""
    from pilot_runner import config
    cmds = dict(config.DEFAULTS["commands"], reference_markers=[], eukcc=[])
    monkeypatch.setitem(config.DEFAULTS, "commands", cmds)
    monkeypatch.setitem(config.DEFAULTS, "qc", dict(config.DEFAULTS["qc"], reference_markers_format="busco"))


def _with_scores(tmp):
    raw_over = {"commands__reference_markers": ["compleasm", "run", "-l", "eukaryota_odb12.2"],
                "commands__eukcc": ["eukcc", "folder"]}
    return make(tmp, **raw_over)


def test_reported_scores_run_in_the_cloud(tmp, monkeypatch, score_settings):
    cfg = _with_scores(tmp)
    run(cfg, only=["SRR0000001"])
    spec = json.loads((tmp / "outbox" / "SRR0000001.qcreq.json").read_text())
    assert spec["reference_markers"] == "eukaryota_odb12.2" and spec["eukcc"] is True
    tools = _scripts(tmp)
    # the fake programs are python scripts, made runnable with this interpreter: a shebang
    # script on Linux, a .cmd wrapper on Windows (which ignores shebangs)
    prog = {}
    for name in ("compleasm", "eukcc"):
        if os.name == "nt":
            w = tools / (name + ".cmd")
            w.write_text(f'@"{sys.executable}" "{tools / (name + ".py")}" %*\r\n')
        else:
            w = tools / name
            w.write_text(f"#!{sys.executable}\n" + (tools / (name + ".py")).read_text())
            w.chmod(0o755)
        prog[name] = str(w)
    assert cloud(tmp, "SRR0000001", monkeypatch, extra=[
        "--compleasm", prog["compleasm"], "--reference-library", str(tmp / "busco_lib"),
        "--eukcc", prog["eukcc"], "--eukcc-db", str(tmp / "eukcc_db")]) == 0
    argv = json.loads((tmp / "cloud" / "SRR0000001" / "euk_qc" / "argv.json").read_text())
    ref = argv[argv.index("--reference-markers") + 1]
    assert (Path(ref) / "bin.1" / "eukaryota_odb12" / "full_table.tsv").is_file()
    assert argv[argv.index("--reference-markers-format") + 1] == "busco"
    assert argv[argv.index("--eukcc") + 1].endswith("eukcc.tsv")
    assert run(cfg, only=["SRR0000001"]) == 0
    out = cfg.results_dir / "SRR0000001" / "qc"
    assert (out / "eukcc" / "eukcc.tsv").is_file()
    assert (out / "reference_markers.out" / "bin.2" / "eukaryota_odb12" / "full_table.tsv").is_file()


def test_missing_score_tools_skip_the_score_not_the_job(tmp, monkeypatch, score_settings):
    cfg = _with_scores(tmp)
    run(cfg, only=["SRR0000001"])
    assert cloud(tmp, "SRR0000001", monkeypatch) == 0
    argv = json.loads((tmp / "cloud" / "SRR0000001" / "euk_qc" / "argv.json").read_text())
    assert "--eukcc" not in argv and "--reference-markers" not in argv
    log = (tmp / "cloud" / "SRR0000001" / "cloud_qc.log").read_text()
    assert "eukcc skipped" in log and "reference_markers skipped" in log
    assert run(cfg, only=["SRR0000001"]) == 0
    assert state(cfg, "SRR0000001")["status"] == "done"


def test_no_score_commands_no_scores(tmp, monkeypatch):
    cfg = make(tmp)
    run(cfg, only=["SRR0000001"])
    spec = json.loads((tmp / "outbox" / "SRR0000001.qcreq.json").read_text())
    assert spec["reference_markers"] == "" and spec["eukcc"] is False
    cloud(tmp, "SRR0000001", monkeypatch)
    log = (tmp / "cloud" / "SRR0000001" / "cloud_qc.log").read_text()
    assert "compleasm" not in log and "eukcc" not in log.lower()
