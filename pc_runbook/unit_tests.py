"""Run the solver's unit and parity tests and write one line per test: <test id><TAB>PASS|FAIL|SKIP|ERROR.

    python unit_tests.py --python-dir "C:/LLM Projects/Algae_ID/mag-research/python" --out tests.txt

The same seven modules as work/wp3/tests.sh, but through pytest, so tests that take a pytest
fixture (package 4's test_soup_trigger_follows_ceiling uses capsys) run instead of being skipped.
The environment (PYTHONPATH, BM_ONEPHASE_LIB, ...) is inherited from the caller. Each module
gets 15 minutes. Needs pytest in the solver's Python.
"""
import argparse
import re
import subprocess
import sys
from pathlib import Path

MODULES = ["test_bucket_solver", "test_engine", "test_modules", "test_overlaps", "test_gc_exposure",
           "test_euk_join", "test_rust_parity"]
WORD = {"PASSED": "PASS", "FAILED": "FAIL", "SKIPPED": "SKIP", "ERROR": "ERROR", "XFAIL": "SKIP", "XPASS": "PASS"}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--python-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    lines = []
    for m in MODULES:
        f = a.python_dir / "opus_onephase" / f"{m}.py"
        if not f.exists():
            lines.append(f"{m}\tSKIP\tmodule not found")
            continue
        try:
            p = subprocess.run([sys.executable, "-m", "pytest", str(f), "-q", "-rA", "-p", "no:cacheprovider",
                                "--color=no"], cwd=a.python_dir, capture_output=True, text=True,
                               encoding="utf-8", errors="replace", timeout=900)
            out = p.stdout + p.stderr
        except subprocess.TimeoutExpired:
            lines.append(f"{m}\tFAIL\ttimed out after 15 minutes")
            continue
        found = 0
        for mm in re.finditer(r"^(PASSED|FAILED|SKIPPED|ERROR|XFAIL|XPASS) (\S+?)(?: - (.*))?$", out, re.M):
            test = mm.group(2).split("::", 1)
            tid = f"{m}::{test[1] if len(test) > 1 else test[0]}"
            lines.append(f"{tid}\t{WORD[mm.group(1)]}\t{(mm.group(3) or '')[:120]}")
            found += 1
        if not found:
            lines.append(f"{m}\tERROR\t{out.strip().splitlines()[-1] if out.strip() else 'no output'}")
    a.out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    n = sum(l.split("\t")[1] == "PASS" for l in lines)
    print(f"{n} of {len(lines)} pass; details in {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
