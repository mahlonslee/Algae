"""Test aid: make worker processes slow to start, as they can be on a loaded Windows PC.

Not used by any test on its own. To rerun the supervisor tests with slow workers, put this folder
on PYTHONPATH and set PILOT_TEST_WORKER_DELAY (seconds):

    PILOT_TEST_WORKER_DELAY=2 PYTHONPATH=src:tests/slow_start python -m pytest tests/test_supervisor.py

    $env:PILOT_TEST_WORKER_DELAY = "2"; $env:PYTHONPATH = "src;tests\slow_start;" + $env:PYTHONPATH

Every `pilot_runner run --worker` process then sleeps that long before it does anything, so before
it takes its job lock. PILOT_TEST_WORKER_DELAY_MODE picks which workers: all (default), fetch
(download-only workers), lane, odd or even (by the last digit of the job's name). A test that acts
before the workers it started hold their locks fails or flakes under one of these.
"""
import os
import sys
import time

_argv = getattr(sys, "orig_argv", [])
_delay = os.environ.get("PILOT_TEST_WORKER_DELAY")
if _delay and "--worker" in _argv:
    _mode = os.environ.get("PILOT_TEST_WORKER_DELAY_MODE", "all")
    _fetch = "--until" in _argv
    _job = _argv[_argv.index("--only") + 1] if "--only" in _argv[:-1] else ""
    _odd = _job[-1:].isdigit() and int(_job[-1]) % 2 == 1
    if _mode == "all" or (_mode == "fetch" and _fetch) or (_mode == "lane" and not _fetch) \
            or (_mode == "odd" and _odd) or (_mode == "even" and not _odd):
        time.sleep(float(_delay))
