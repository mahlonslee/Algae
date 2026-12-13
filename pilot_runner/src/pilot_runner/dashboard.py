"""pilot_dashboard.html: charts of the results report, in one file that works offline.

The page is ``dashboard_assets/dashboard.html`` (plain HTML, CSS and JavaScript, no
library and no internet). The report's JSON (what ``pilot_report.json`` holds) is put
inside it, so double-clicking the file on the PC shows the charts. The page can also
open another ``pilot_report.json`` (button or drag and drop), for example a report
written with other cut-offs.

    python -m pilot_runner.dashboard D:\\Algae_Data\\pilot\\report\\pilot_report.json [--out page.html]

writes a page from a saved JSON without the runner's config.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ASSET = Path(__file__).with_name("dashboard_assets") / "dashboard.html"
MARK = "/*__PILOT_REPORT_JSON__*/null"


def _embed(rep: dict) -> str:
    text = json.dumps(rep, default=str, separators=(",", ":"), ensure_ascii=False)
    # inside <script>, "</script" would close the tag and "<!--" changes how it is parsed:
    # write every "<" as its JSON escape, which JSON.parse reads back as "<"
    return text.replace("<", "\\u003c").replace("\u2028", "\\u2028").replace("\u2029", "\\u2029")


def render_dashboard(rep: dict, synthetic: bool = False) -> str:
    """The page, with the report inside. synthetic=True marks every chart as made-up data."""
    page = ASSET.read_text(encoding="utf-8")
    if MARK not in page:
        raise RuntimeError(f"{ASSET} has lost its data marker {MARK!r}")
    data = dict(rep)
    if synthetic:
        data["synthetic"] = True
    return page.replace(MARK, _embed(data), 1)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m pilot_runner.dashboard",
                                 description="Write pilot_dashboard.html from a saved pilot_report.json")
    ap.add_argument("json", help="pilot_report.json written by 'pilot_runner report'")
    ap.add_argument("--out", help="the page to write (default: pilot_dashboard.html next to the JSON)")
    a = ap.parse_args(argv)
    src = Path(a.json)
    rep = json.loads(src.read_text(encoding="utf-8-sig"))
    out = Path(a.out) if a.out else src.with_name("pilot_dashboard.html")
    out.write_text(render_dashboard(rep, synthetic=bool(rep.get("synthetic"))), encoding="utf-8")
    print(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
