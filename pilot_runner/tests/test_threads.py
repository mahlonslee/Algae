"""Every tool's thread pools stay within [run] threads (Dan's CPU limit)."""

import copy

from pilot_runner.config import DEFAULTS, Config


def test_thread_pools_capped_at_run_threads(tmp_path):
    raw = copy.deepcopy(DEFAULTS)
    raw["run"]["threads"] = 24
    raw["stage_env"]["bin"] = {"OMP_NUM_THREADS": "4"}
    env = Config(raw).env_for("bin")
    assert env["BM_ONEPHASE_THREADS"] == "24" and env["NUMBA_NUM_THREADS"] == "24"
    assert env["OMP_NUM_THREADS"] == "4"      # an explicit setting wins
