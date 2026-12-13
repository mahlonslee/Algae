#!/usr/bin/env python3
"""Gather step for workflow 6 (code review): write one review input file per change.

A review input is a single Markdown file: a title, the author's description (if any),
then the diff, then any results file. It is the whole user message of one batch
request; the reviewer instructions in instructions.md are the shared system prompt.

From diff files already on disk (as for the package 3 review):
  py gather_review.py --title "Package 3, Revision 6" --out inputs\\wp3-rev6.md ^
      --diff ..\\..\\research\\review\\wp3_rev6.part1-rust.diff ^
      --diff ..\\..\\research\\review\\wp3_rev6.part2-python.diff ^
      --results ..\\..\\research\\review\\wp3_rev6.results.md

From a commit in the repository (a squash-merged pull request, or a branch head):
  py gather_review.py --title "PR 28: mag_submit" --git-commit f228633 ^
      --description pr28_body.md --exclude "*/data/*" --exclude "data/*" --out inputs\\pr28.md

Standard library and git only. No API calls.
"""
from __future__ import annotations

import argparse
import fnmatch
import re
import subprocess
import sys
from pathlib import Path

# Above this many characters a single input risks a slow, costly review; split it.
WARN_CHARS = 400_000


def git_diff(commit: str, base: str | None, repo: Path) -> str:
    rng = [f"{base}", commit] if base else [f"{commit}^", commit]
    r = subprocess.run(["git", "-C", str(repo), "diff", "--no-color", "--no-ext-diff", *rng],
                       capture_output=True, text=True, encoding="utf-8", errors="replace")
    if r.returncode != 0:
        raise SystemExit(f"git diff failed: {r.stderr.strip()}")
    return r.stdout


def fenced(lang: str, body: str) -> list[str]:
    """A code block whose fence is longer than any backtick run inside, so a diff of
    Markdown that itself holds ``` cannot close it early."""
    longest = max((len(m) for m in re.findall(r"`+", body)), default=0)
    fence = "`" * max(3, longest + 1)
    return [fence + lang, body.rstrip(), fence]


def drop_files(diff: str, patterns: list[str]) -> tuple[str, list[str]]:
    """Remove whole file sections whose path matches any pattern."""
    if not patterns:
        return diff, []
    parts = re.split(r"(?m)^(?=diff --git )", diff)
    kept, dropped = [], []
    for part in parts:
        m = re.match(r"diff --git a/(\S+) b/(\S+)", part)
        path = m.group(2) if m else ""
        if path and any(fnmatch.fnmatch(path, p) for p in patterns):
            dropped.append(path)
        else:
            kept.append(part)
    return "".join(kept), dropped


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--title", required=True)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--description", type=Path, help="the author's description (Markdown)")
    p.add_argument("--diff", type=Path, action="append", default=[], help="a diff file; repeat for parts")
    p.add_argument("--git-commit", help="diff this commit against its parent (or --git-base)")
    p.add_argument("--git-base", help="base commit for --git-commit")
    p.add_argument("--repo", type=Path, default=Path("."), help="repository for --git-commit")
    p.add_argument("--results", type=Path, action="append", default=[], help="a results or notes file")
    p.add_argument("--exclude", action="append", default=[], help="glob of file paths to leave out of a git diff")
    a = p.parse_args(argv)

    if not a.diff and not a.git_commit:
        p.error("give --diff or --git-commit")
    out = [f"# Change to review: {a.title}", ""]
    if a.description:
        out += ["## Author's description", "", a.description.read_text(encoding="utf-8").strip(), ""]
    note = []
    for i, d in enumerate(a.diff, 1):
        label = f" (part {i} of {len(a.diff)}: {d.name})" if len(a.diff) > 1 else f" ({d.name})"
        out += [f"## Diff{label}", "", *fenced("diff", d.read_text(encoding="utf-8", errors="replace")), ""]
    if a.git_commit:
        diff, dropped = drop_files(git_diff(a.git_commit, a.git_base, a.repo), a.exclude)
        if dropped:
            note.append("Left out of the diff (data files, not code): " + ", ".join(dropped))
        out += [f"## Diff (git {a.git_base + '..' if a.git_base else ''}{a.git_commit})", "",
                *fenced("diff", diff), ""]
    for r in a.results:
        out += [f"## Results ({r.name})", "", r.read_text(encoding="utf-8").strip(), ""]
    if note:
        out += ["## Note from the person preparing this review", "", *note, ""]
    text = "\n".join(out)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(text, encoding="utf-8")
    print(f"wrote {a.out} ({len(text):,} characters, about {len(text) // 3:,} tokens)")
    if len(text) > WARN_CHARS:
        print("warning: this input is large; consider splitting it by area", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
