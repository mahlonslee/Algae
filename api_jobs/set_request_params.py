"""Add request settings that batch_run.py build does not write, before a job is submitted.

batch_run.py build writes plain Messages requests. Claude Sonnet 5.5 and Claude Haiku 5.5 think
(adaptive thinking) by default, and thinking tokens count against max_tokens: the first
code-review pilot spent all 6,000 of its tokens on thinking and returned no review text.
This sets the effort level (how much the model thinks) on every request of a built job, and
optionally turns thinking off.

    py set_request_params.py --job cr-pilot-20261217-1700 --effort medium
    py set_request_params.py --job t5-run --thinking off       # Haiku: thinking disabled

The job's requests.jsonl is rewritten in place. It refuses a job that was already submitted.
Standard library only.
"""
import argparse
import json
import os
import pathlib
import sys

EFFORTS = ("low", "medium", "high", "xhigh", "max")
# How each model family turns thinking off (Sonnet 5.5 rejects "disabled").
# Prefixes, so a dated or suffixed ID still matches.
THINKING_OFF = {"claude-sonnet-5-5": {"type": "between_tools"}}


def jobs_dir():
    home = os.environ.get("OFFLOAD_HOME") or str(pathlib.Path.home() / ".api-credit-offload")
    return pathlib.Path(home) / "jobs"


def apply(params, effort=None, thinking=None):
    if effort:
        params.setdefault("output_config", {})["effort"] = effort
    if thinking == "off":
        model = params.get("model", "")
        off = next((v for k, v in THINKING_OFF.items() if model.startswith(k)), {"type": "disabled"})
        params["thinking"] = dict(off)
    elif thinking == "adaptive":
        params["thinking"] = {"type": "adaptive"}
    return params


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--job", required=True)
    ap.add_argument("--effort", choices=EFFORTS)
    ap.add_argument("--thinking", choices=("adaptive", "off"))
    a = ap.parse_args(argv)
    if not (a.effort or a.thinking):
        ap.error("give --effort and/or --thinking")
    if a.thinking == "off" and a.effort in ("xhigh", "max"):
        ap.error("thinking can only be turned off at effort high or below")
    jd = jobs_dir() / a.job
    path = jd / "requests.jsonl"
    if (jd / "state.json").exists():
        print(f"{a.job} was already submitted; its requests can't change.", file=sys.stderr)
        return 1
    if not path.exists():
        print(f"No requests at {path}. Run batch_run.py build first.", file=sys.stderr)
        return 1
    lines = [ln for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    out = []
    for ln in lines:
        r = json.loads(ln)
        apply(r["params"], a.effort, a.thinking)
        out.append(json.dumps(r, ensure_ascii=False))
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    print(f"Set {', '.join(f'{k}={v}' for k, v in (('effort', a.effort), ('thinking', a.thinking)) if v)} "
          f"on {len(out)} requests of {a.job}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
