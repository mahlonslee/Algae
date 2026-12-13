"""The host-genome screen in the qc step, with the real host_filter package."""

import os
import random
import subprocess
import sys
from pathlib import Path

import pytest

from test_runner import make, network_ok, run, state  # noqa: F401  (fixture)

from pilot_runner.config import ConfigError
from pilot_runner.jobs import build_jobs, host_names

HOST_FILTER_SRC = Path(__file__).resolve().parents[2] / "host_filter" / "src"


def _seq(n, seed):
    return "".join(random.Random(seed).choices("ACGT", k=n))


def _sketch(tmp, name, seq):
    fa = tmp / f"{name}.fa"
    fa.write_text(f">{name}_chr1\n{seq}\n")
    out = tmp / "host db" / f"{name}.hsk"
    out.parent.mkdir(exist_ok=True)
    env = {**os.environ, "PYTHONPATH": str(HOST_FILTER_SRC)}
    subprocess.run([sys.executable, "-m", "host_filter", "build", "--fasta", str(fa), "--name", name,
                    "--out", str(out), "--scaled", "10"], check=True, env=env)
    return out


@pytest.mark.skipif(not HOST_FILTER_SRC.is_dir(), reason="host_filter is not next to pilot_runner")
def test_qc_screens_bins_against_the_jobs_hosts(tmp):
    coral = _seq(60_000, 1)
    human = _seq(60_000, 2)
    extra = tmp / "extra.fa"
    extra.write_text(f">coral_ctg depth=5\n{coral[10_000:20_000]}\n>alga_ctg depth=40\n{_seq(8_000, 3)}\n")
    sk_coral, sk_human = _sketch(tmp, "acropora", coral), _sketch(tmp, "human", human)
    cfg = make(tmp, paths__host_filter_src=str(HOST_FILTER_SRC),
               env={"FAKE_STATE": str(tmp / "fake_state"), "FAKE_BIN_EXTRA": str(extra)},
               host={"sketches": {"acropora": str(sk_coral), "human": str(sk_human)},
                     "default": ["human"], "by_job": {"SRR0000001": ["acropora"]}})
    assert run(cfg, only=["SRR0000001", "SRR0000004"]) == 0

    qc = state(cfg, "SRR0000001")["stages"]["qc"]["facts"]
    assert qc["host_genomes"] == ["human", "acropora"]
    assert qc["host_contigs"] == 1 and qc["host_mb"] == 0.01
    table = (cfg.results_dir / "SRR0000001" / "qc" / "host_screen.tsv").read_text()
    row = next(l.split("\t") for l in table.splitlines() if l.startswith("coral_ctg\t"))
    assert row[6] == "acropora" and row[7] == "host"
    assert next(l for l in table.splitlines() if l.startswith("alga_ctg\t")).split("\t")[7] == "clean"
    assert (cfg.results_dir / "SRR0000001" / "qc" / "host_screen.bins.tsv").is_file()

    # the other job is screened against the default host only, and finds nothing
    qc4 = state(cfg, "SRR0000004")["stages"]["qc"]["facts"]
    assert qc4["host_genomes"] == ["human"] and qc4["host_contigs"] == 0


def test_no_hosts_configured_means_no_screen(tmp):
    cfg = make(tmp)
    assert run(cfg, only=["SRR0000001"]) == 0
    qc = state(cfg, "SRR0000001")["stages"]["qc"]["facts"]
    assert "host_genomes" not in qc
    assert not (cfg.results_dir / "SRR0000001" / "qc" / "host_screen.tsv").exists()


def test_host_names_by_habitat_and_coassembly(tmp):
    cfg = make(tmp, host={"sketches": {"human": "h.hsk", "acropora": "a.hsk", "hydra": "y.hsk"},
                          "default": ["human"], "by_habitat": {"pond": ["hydra"], "reef": ["acropora"]},
                          "by_job": {"co_set": ["acropora", "human"]}},
               coassembly=[{"name": "set", "runs": ["SRR0000001", "SRR0000004"]}])
    jobs = {j.name: j for j in build_jobs(cfg)}
    assert host_names(cfg, jobs["SRR0000001"]) == ["human", "hydra"]
    assert jobs["co_set"].runs[0].habitat == "pond"
    assert host_names(cfg, jobs["co_set"]) == ["human", "hydra", "acropora"]


def test_coassembly_takes_its_runs_by_job_hosts(tmp):
    """HF-1: prepare_hosts keys [host.by_job] by run accession; a co-assembly of those runs needs them."""
    cfg = make(tmp, host={"sketches": {"human": "h.hsk", "acropora": "a.hsk", "hydra": "y.hsk"},
                          "default": ["human"],
                          "by_job": {"SRR0000001": ["acropora"], "SRR0000004": ["hydra", "acropora"]}},
               coassembly=[{"name": "set", "runs": ["SRR0000001", "SRR0000004"]},
                           {"name": "other", "runs": ["SRR0000002"]}])
    jobs = {j.name: j for j in build_jobs(cfg)}
    assert host_names(cfg, jobs["co_set"]) == ["human", "acropora", "hydra"]
    assert host_names(cfg, jobs["co_other"]) == ["human"]
    assert host_names(cfg, jobs["SRR0000001"]) == ["human", "acropora"]


@pytest.mark.parametrize("host,msg", [
    ({"sketches": {"human": "h.hsk"}, "default": ["coral"]}, "no sketch for host"),
    ({"sketches": {"human": ""}}, "must map each host name"),
    ({"sketches": {"human": "h.hsk"}, "by_habitat": {"reef": "human"}}, "must be a list"),
    ({"min_containment": 0}, "min_containment"),
    ({"min_containment": True}, "min_containment"),
    ({"min_hits": 2.5}, "min_hits"),
    ({"min_hits": "3"}, "min_hits"),
    ({"bogus": 1}, "unknown setting"),
])
def test_host_config_errors(tmp, host, msg):
    with pytest.raises(ConfigError, match=msg):
        make(tmp, host=host)


@pytest.mark.skipif(not HOST_FILTER_SRC.is_dir(), reason="host_filter is not next to pilot_runner")
def test_missing_sketch_fails_the_qc_step(tmp):
    cfg = make(tmp, paths__host_filter_src=str(HOST_FILTER_SRC),
               host={"sketches": {"human": str(tmp / "nope.hsk")}, "default": ["human"]})
    run(cfg, only=["SRR0000001"])
    st = state(cfg, "SRR0000001")
    assert st["status"] == "failed"
    assert st["error"].startswith("qc: host_filter exited with code 2") and "nope.hsk" in st["error"]
