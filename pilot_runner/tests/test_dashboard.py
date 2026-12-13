"""pilot_dashboard.html: written with the report, the report's data inside it, safe to open offline."""

import json
import os
import re
import subprocess
import sys

from pilot_runner import dashboard
from test_results import OST, SRC, by, make_report, setup


def embedded(page: str) -> dict:
    m = re.search(r'<script id="report-data" type="application/json">(.*?)</script>', page, re.S)
    assert m, "no data block in the page"
    return json.loads(m.group(1))


def test_report_writes_the_dashboard(tmp):
    cfg, store = setup(tmp)
    out, rep = make_report(cfg, store)
    page = (out / "pilot_dashboard.html").read_text(encoding="utf-8")
    data = embedded(page)
    assert data["bins"] == rep["bins"] and data["samples"] == rep["samples"]
    assert data["rollup"]["tiers"] == rep["rollup"]["tiers"]
    assert "synthetic" not in data
    # offline: nothing is fetched from the internet
    assert not re.search(r'(src|href)=["\']https?://', page)
    # the tree view gets the full lineages (in the JSON, not in the TSV columns)
    b = by(rep["bins"], job="SRR0000001", bin="bin.1")
    assert b["lineage_18S"] == OST and b["lineage_plastid"] == OST
    assert "lineage_18S" not in (out / "pilot_bins.tsv").read_text(encoding="utf-8-sig").splitlines()[0]


def test_text_that_could_close_the_script_tag_is_escaped():
    rep = {"bins": [{"bin": "</script><script>alert(1)</script>", "flags": "<!-- x"}], "samples": [],
           "rollup": {}}
    page = dashboard.render_dashboard(rep, synthetic=True)
    block = page.split('<script id="report-data" type="application/json">', 1)[1]
    assert block.index("</script>") > block.index("alert(1)")      # the first </script> is the real one
    data = embedded(page)
    assert data["bins"][0]["bin"] == rep["bins"][0]["bin"] and data["synthetic"] is True


def test_dashboard_command_from_a_saved_json(tmp):
    cfg, store = setup(tmp)
    out, rep = make_report(cfg, store)
    (out / "pilot_dashboard.html").unlink()
    dest = tmp / "elsewhere" / "dash.html"
    dest.parent.mkdir()
    r = subprocess.run([sys.executable, "-m", "pilot_runner.dashboard", str(out / "pilot_report.json"),
                        "--out", str(dest)], env=dict(os.environ, PYTHONPATH=SRC), capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert embedded(dest.read_text(encoding="utf-8"))["bins"] == rep["bins"]
    r = subprocess.run([sys.executable, "-m", "pilot_runner.dashboard", str(out / "pilot_report.json")],
                       env=dict(os.environ, PYTHONPATH=SRC), capture_output=True, text=True)
    assert r.returncode == 0 and (out / "pilot_dashboard.html").is_file()


def test_a_broken_dashboard_never_costs_the_report(tmp, monkeypatch):
    cfg, store = setup(tmp)

    def boom(rep, synthetic=False):
        raise RuntimeError("template lost")
    monkeypatch.setattr("pilot_runner.results.render_dashboard", boom)
    out, rep = make_report(cfg, store)
    assert (out / "pilot_bins.tsv").is_file() and (out / "pilot_report.html").is_file()
    assert not (out / "pilot_dashboard.html").exists()


def test_synthetic_demo_runs_twice_into_the_same_folder(tmp, monkeypatch):
    # C4: Windows' Path.rename refuses an existing target; the second run must still work
    import importlib.util
    from pathlib import Path
    spec = importlib.util.spec_from_file_location(
        "dashboard_demo", Path(__file__).resolve().parents[1] / "dryrun" / "dashboard_demo.py")
    demo = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(demo)
    real = Path.rename

    def windows_rename(self, target):
        if Path(target).exists():
            raise FileExistsError(f"[WinError 183] {target}")
        return real(self, target)
    monkeypatch.setattr(Path, "rename", windows_rename)
    out = tmp / "demo"
    demo.build(out, seed=1, n_jobs=6)
    demo.build(out, seed=1, n_jobs=6)
    names = sorted(p.name for p in out.glob("*.tsv"))
    assert names and all(n.startswith("SYNTHETIC_") and not n.startswith("SYNTHETIC_SYNTHETIC_") for n in names)
