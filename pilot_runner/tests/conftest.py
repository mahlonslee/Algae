import csv
import json
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).parent
FAKE = str(HERE / "fake_tools" / "fake_tool.py")
PKGS = str(HERE / "fake_pkgs")

ROWS = [
    # rank, acc, slice, gbp_total, layout
    (1, "SRR0000001", "E_positive_control", 4.0, "PAIRED"),     # small: prefetch + fasterq-dump
    (2, "SRR0000002", "A_coverage_ready", 40.0, "PAIRED"),      # big: streamed, first N spots
    (3, "SRR0000003", "C_habitat_explore", 2.0, "SINGLE"),      # single-end: skipped by default
    (4, "SRR0000004", "A_coverage_ready", 8.0, "PAIRED"),
]


def write_shortlist(path: Path, rows=ROWS):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "acc", "slice", "gbp_total", "librarylayout", "dominant_genus", "habitat"])
        for r in rows:
            w.writerow([r[0], r[1], r[2], r[3], r[4], "Testella", "pond"])


def base_config(tmp: Path) -> dict:
    sl = tmp / "shortlist.csv"
    write_shortlist(sl)
    for d in ("refs", "taxdump"):
        (tmp / d).mkdir(exist_ok=True)
    fake = ["{python}", FAKE]
    return {
        "paths": {"shortlist": str(sl), "work": str(tmp / "nvme scratch"), "data": str(tmp / "D data"),
                  "euk_qc_src": PKGS, "markers_src": PKGS},
        "run": {"cap_gbp": 10, "threads": 2, "max_ram_gb": 0, "fetch_ahead": 1, "assembly_scratch_gb": 0,
                "min_free_work_gb": 0, "min_free_data_gb": 0, "prevent_sleep": False, "ram_wait_minutes": 0,
                # tiny synthetic reads: size estimates must not depend on the test machine's free disk
                "fastq_gb_per_gbp": 0.001, "sra_gb_per_gbp": 0.001, "disk_wait_hours": 0.001},
        "network": {"check_hosts": ["127.0.0.1"], "retries": 1, "backoff_s": 0, "poll_s": 0.01,
                    "offline_wait_hours": 0.001},
        "env": {"FAKE_STATE": str(tmp / "fake_state")},
        "stage_env": {"bin": {"PYTHONPATH": PKGS}},
        "commands": {
            "prefetch": fake + ["prefetch", "{acc}", "--output-directory", "{sra_dir}"],
            "fasterq_dump": fake + ["fasterq-dump", "{sra_file}", "--outdir", "{out}", "--temp", "{tmp}"],
            "probe": fake + ["fastq-dump", "--skip-technical", "-X", "{probe_spots}", "-Z", "{acc}"],
            "stream": fake + ["fastq-dump", "-X", "{max_spots}", "--outdir", "{out}", "{acc}"],
            "assemble": fake + ["bm-graph", "--out", "{out}", "--threads", "{threads}", "--pairs", "{pairs}",
                                "--max-bases", "{max_bases}"],
            "diamond": fake + ["diamond", "-q", "{query}", "-o", "{out}"],
        },
        "qc": {"min_bin_mb": 0.003, "diamond_db": str(tmp / "refs"), "taxdump": str(tmp / "taxdump")},
        "place": {"refs": str(tmp / "refs")},
    }


def calls(tmp: Path) -> list[dict]:
    p = tmp / "fake_state" / "calls.jsonl"
    if not p.exists():
        return []
    return [json.loads(l) for l in p.read_text().splitlines()]


def write_toml(path: Path, cfg: dict) -> None:
    def val(v):
        if isinstance(v, bool):
            return "true" if v else "false"
        if isinstance(v, (int, float)):
            return repr(v)
        if isinstance(v, str):
            return json.dumps(v)
        if isinstance(v, list):
            return "[" + ", ".join(val(x) for x in v) + "]"
        raise TypeError(v)

    lines = []

    def section(name, d):
        simple = {k: v for k, v in d.items() if not isinstance(v, dict)}
        nested = {k: v for k, v in d.items() if isinstance(v, dict)}
        if simple or not nested:
            lines.append(f"[{name}]")
            for k, v in simple.items():
                lines.append(f"{json.dumps(k)} = {val(v)}")
        for k, v in nested.items():
            section(f"{name}.{k}", v)

    for name, d in cfg.items():
        if isinstance(d, list):
            for item in d:
                lines.append(f"[[{name}]]")
                for k, v in item.items():
                    lines.append(f"{k} = {val(v)}")
        else:
            section(name, d)
    path.write_text("\n".join(lines) + "\n")


@pytest.fixture
def tmp(tmp_path):
    return tmp_path
