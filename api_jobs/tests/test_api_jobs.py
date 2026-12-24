"""Offline tests for the API job inputs: the NCBI gather step against a stand-in
E-utilities server, the code-review gather step, and the prompts' fixed references.
No network, no Claude API."""
from __future__ import annotations

import csv
import http.server
import importlib.util
import json
import os
import re
import subprocess
import sys
import threading
import urllib.parse
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
JOBS = HERE.parent
REPO = JOBS.parent

BIOSAMPLE_XML = """<?xml version="1.0"?>
<BioSampleSet>
 <BioSample accession="SAMN1">
  <Ids><Id db="BioSample">SAMN1</Id><Id db="SRA">SRS1</Id></Ids>
  <Description><Title>Raceway pond day 14</Title><Organism taxonomy_id="1" taxonomy_name="pond metagenome"/>
   <Comment><Paragraph>Outdoor pond culture.</Paragraph></Comment></Description>
  <Attributes>
   <Attribute attribute_name="isolation source" harmonized_name="isolation_source">raceway pond</Attribute>
   <Attribute attribute_name="collection date" harmonized_name="collection_date">2019-07</Attribute>
   <Attribute attribute_name="env_biome">freshwater biome</Attribute>
  </Attributes>
 </BioSample>
 <BioSample accession="SAMEA2">
  <Ids><Id db="BioSample">SAMEA2</Id><Id db="SRA">ERS2</Id></Ids>
  <Description><Title>Sponge tissue</Title><Organism taxonomy_name="metagenome"/></Description>
  <Attributes/>
 </BioSample>
</BioSampleSet>"""

BIOPROJECT_XML = """<?xml version="1.0"?>
<RecordSet>
 <DocumentSummary uid="11"><Project><ProjectID><ArchiveID accession="PRJNA1" archive="NCBI" id="11"/></ProjectID>
  <ProjectDescr><Name>ponds</Name><Title>Algal production ponds</Title>
   <Description>Metagenomes of algal production ponds to monitor contamination.</Description></ProjectDescr>
 </Project></DocumentSummary>
</RecordSet>"""


class _Eutils(http.server.BaseHTTPRequestHandler):
    calls: list = []

    def log_message(self, *a):
        pass

    def do_POST(self):
        tool = self.path.rsplit("/", 1)[-1].split(".")[0]
        q = urllib.parse.parse_qs(self.rfile.read(int(self.headers["Content-Length"])).decode())
        _Eutils.calls.append((tool, q))
        if tool == "esearch":
            db = q["db"][0]
            body = json.dumps({"esearchresult": {"count": "2", "webenv": db, "querykey": "1"}}).encode()
        else:
            body = (BIOSAMPLE_XML if q["db"][0] == "biosample" else BIOPROJECT_XML).encode()
        self.send_response(200)
        self.end_headers()
        self.wfile.write(body)


@pytest.fixture()
def eutils(monkeypatch):
    srv = http.server.HTTPServer(("127.0.0.1", 0), _Eutils)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    _Eutils.calls = []
    monkeypatch.setenv("NCBI_TEST_EUTILS", f"http://127.0.0.1:{srv.server_port}")
    spec = importlib.util.spec_from_file_location("ncbi_text", JOBS / "ncbi_text.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    yield mod
    srv.shutdown()


def _table(tmp_path):
    t = tmp_path / "runs.csv"
    with open(t, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["acc", "bioproject", "biosample", "organism", "secret"])
        w.writerow(["SRR1", "PRJNA1", "SAMN1", "pond metagenome", "x"])
        w.writerow(["ERR2", "PRJEB2", "ERS2", "metagenome", "y"])
        w.writerow(["SRR3", "PRJNA1", "SAMN404", "metagenome", "z"])
    return t


def test_gather_writes_one_file_per_run(eutils, tmp_path):
    runs = tmp_path / "runs.txt"
    runs.write_text("# comment\nSRR1   # pond\nERR2\nSRR3\n")
    out = tmp_path / "out"
    assert eutils.main(["--table", str(_table(tmp_path)), "--runs", str(runs), "--out", str(out),
                        "--columns", "acc,organism", "--pause", "0"]) == 0
    a = (out / "SRR1.md").read_text(encoding="utf-8")
    assert "- isolation_source: raceway pond" in a
    assert "- env_biome: freshwater biome" in a
    assert "Algal production ponds" in a and "monitor contamination" in a
    assert "secret" not in a  # only the chosen columns
    # one esearch+efetch per database, not per run
    assert [c[0] for c in _Eutils.calls] == ["esearch", "efetch", "esearch", "efetch"]
    assert "PRJNA1[PRJA]" in _Eutils.calls[2][1]["term"][0]
    # BioProject PRJEB2 is missing: no file, so the next run retries it
    assert not (out / "ERR2.md").exists()
    assert not (out / "SRR3.md").exists()  # BioSample missing: likewise
    # history fetches must ask for every record, not E-utilities' default of 20
    assert all(c[1].get("retmax") == ["2"] for c in _Eutils.calls if c[0] == "efetch")
    assert eutils.main(["--table", str(_table(tmp_path)), "--runs", str(runs), "--out", str(out),
                        "--allow-missing-bioproject", "--pause", "0"]) == 0
    b = (out / "ERR2.md").read_text(encoding="utf-8")
    assert "Sponge tissue" in b  # found by its ERS alias
    assert "## Source BioProject PRJEB2\n\n(not found at NCBI)" in b


def test_gather_skips_existing_and_rejects_unknown(eutils, tmp_path):
    t = _table(tmp_path)
    out = tmp_path / "out"
    assert eutils.main(["--table", str(t), "--runs", "all", "--out", str(out), "--pause", "0"]) == 0
    n = len(_Eutils.calls)
    # exit 1: the one run left to fetch is still missing at NCBI
    assert eutils.main(["--table", str(t), "--runs", "all", "--out", str(out), "--pause", "0"]) == 1
    # only ERR2 and SRR3, the runs left incomplete, are looked up again
    assert len(_Eutils.calls) == n + 4
    assert _Eutils.calls[n][1]["term"][0] == "ERS2[accn] OR SAMN404[accn]"
    bad = tmp_path / "bad.txt"
    bad.write_text("SRR999\n")
    assert eutils.main(["--table", str(t), "--runs", str(bad), "--out", str(out), "--pause", "0"]) == 2


def test_pilot_lists_are_in_their_tables():
    t5 = {r["acc"] for r in csv.DictReader(open(JOBS / "tier5_triage" / "tier5_runs.csv", encoding="utf-8"))}
    assert len(t5) == 738
    sl = {r["acc"] for r in csv.DictReader(open(REPO / "research" / "pilot-shortlist" / "algae_pilot_shortlist.csv",
                                                encoding="utf-8"))}
    for path, table, n in [("tier5_triage/pilot_runs.txt", t5, 5), ("tier5_triage/spare_runs.txt", t5, 3),
                           ("habitat_metadata/pilot_runs.txt", sl, 4)]:
        runs = [ln.split("#")[0].strip() for ln in (JOBS / path).read_text(encoding="utf-8").splitlines()]
        runs = [r for r in runs if r]
        assert len(runs) == n, path
        assert set(runs) <= table, path


def test_habitat_prompt_matches_mag_submit_defaults():
    sys.path.insert(0, str(REPO / "mag_submit" / "src"))
    try:
        from mag_submit.metadata import HABITAT_DEFAULTS
    finally:
        sys.path.pop(0)
    text = (JOBS / "habitat_metadata" / "instructions.md").read_text(encoding="utf-8")
    for hab, d in HABITAT_DEFAULTS.items():
        if d:
            row = f"| {hab} | {d['env_broad_scale']} | {d['env_local_scale']} | {d['env_medium']} |"
            assert row in text, hab
    # every ENVO id in the prompt comes from the defaults or is the [ENVO:?] placeholder
    allowed = {m for d in HABITAT_DEFAULTS.values() for v in d.values() for m in re.findall(r"ENVO:\d+", v)}
    assert set(re.findall(r"ENVO:\d+", text)) <= allowed


def test_gather_review_from_git(tmp_path):
    repo = tmp_path / "r"
    repo.mkdir()
    git = ["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@example.invalid"]
    subprocess.run(git[:3] + ["init", "-q"], check=True)
    (repo / "a.py").write_text("x = 1\n")
    subprocess.run(git + ["add", "."], check=True)
    subprocess.run(git + ["commit", "-qm", "one"], check=True)
    (repo / "a.py").write_text("x = 2\n")
    (repo / "data").mkdir()
    (repo / "data" / "big.txt").write_text("lots\n")
    subprocess.run(git + ["add", "."], check=True)
    subprocess.run(git + ["commit", "-qm", "two"], check=True)
    out = tmp_path / "review.md"
    r = subprocess.run([sys.executable, str(JOBS / "code_review" / "gather_review.py"), "--title", "T",
                        "--git-commit", "HEAD", "--repo", str(repo), "--exclude", "data/*", "--out", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    s = out.read_text(encoding="utf-8")
    assert "+x = 2" in s and "big.txt" not in s.split("## Note")[0]
    assert "Left out of the diff (data files, not code): data/big.txt" in s


def test_review_fence_survives_backticks_in_the_diff(tmp_path):
    d = tmp_path / "x.diff"
    d.write_text("diff --git a/R.md b/R.md\n ```\n+text\n ```\n")
    out = tmp_path / "r.md"
    subprocess.run([sys.executable, str(JOBS / "code_review" / "gather_review.py"), "--title", "T",
                    "--diff", str(d), "--out", str(out)], check=True, capture_output=True)
    s = out.read_text(encoding="utf-8")
    assert "````diff\n" in s and "\n````\n" in s


def test_esearch_error_is_reported(eutils, tmp_path, monkeypatch):
    def bad(self, tool, **params):
        return json.dumps({"esearchresult": {"ERROR": "Invalid query"}}).encode()
    monkeypatch.setattr(eutils.Eutils, "get", bad)
    runs = tmp_path / "runs.txt"
    runs.write_text("SRR1\n")
    assert eutils.main(["--table", str(_table(tmp_path)), "--runs", str(runs), "--out", str(tmp_path / "o"),
                        "--pause", "0"]) == 1


def test_committed_review_inputs_exist():
    names = sorted(p.name for p in (JOBS / "code_review" / "inputs").glob("*.md"))
    assert names == ["pr27-dashboard.md", "pr28-mag-submit.md", "wp3-rev6.md"]
    wp3 = (JOBS / "code_review" / "inputs" / "wp3-rev6.md").read_text(encoding="utf-8")
    assert "part 3 of 3" in wp3 and "## Results (wp3_rev6.results.md)" in wp3
    # the benchmark review itself must never leak into the input
    assert "Must close before merge" not in wp3


def test_set_request_params(tmp_path, monkeypatch):
    jd = tmp_path / "jobs" / "j1"
    jd.mkdir(parents=True)
    reqs = [{"custom_id": "a", "params": {"model": "claude-sonnet-5-5", "max_tokens": 16000}},
            {"custom_id": "b", "params": {"model": "claude-haiku-5-5", "max_tokens": 500}}]
    (jd / "requests.jsonl").write_text("\n".join(json.dumps(r) for r in reqs) + "\n", encoding="utf-8")
    monkeypatch.setenv("OFFLOAD_HOME", str(tmp_path))
    script = str(HERE.parent / "set_request_params.py")
    assert subprocess.run([sys.executable, script, "--job", "j1", "--effort", "medium",
                           "--thinking", "off"]).returncode == 0
    got = [json.loads(ln) for ln in (jd / "requests.jsonl").read_text(encoding="utf-8").splitlines()]
    assert got[0]["params"]["output_config"] == {"effort": "medium"}
    assert got[0]["params"]["thinking"] == {"type": "between_tools"}
    assert got[1]["params"]["thinking"] == {"type": "disabled"}
    assert got[1]["params"]["max_tokens"] == 500
    (jd / "state.json").write_text("{}", encoding="utf-8")
    assert subprocess.run([sys.executable, script, "--job", "j1", "--effort", "low"]).returncode == 1


class _Busy(_Eutils):
    """Answers 429 with Retry-After on the first request, then like _Eutils."""
    busy = 1

    def do_POST(self):
        if _Busy.busy:
            _Busy.busy -= 1
            self.rfile.read(int(self.headers["Content-Length"]))
            _Eutils.calls.append(("429", {}))
            self.send_response(429)
            self.send_header("Retry-After", "7")
            self.end_headers()
            return
        super().do_POST()


def test_gather_waits_after_429_and_sends_email(eutils, tmp_path, monkeypatch):
    srv = http.server.HTTPServer(("127.0.0.1", 0), _Busy)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    monkeypatch.setattr(eutils, "EUTILS", f"http://127.0.0.1:{srv.server_port}")
    monkeypatch.setenv("NCBI_EMAIL", "someone@example.org")
    _Busy.busy = 1
    waits = []
    monkeypatch.setattr(eutils.time, "sleep", waits.append)
    runs = tmp_path / "runs.txt"
    runs.write_text("SRR1\n")
    try:
        assert eutils.main(["--table", str(_table(tmp_path)), "--runs", str(runs), "--out", str(tmp_path / "o")]) == 0
    finally:
        srv.shutdown()
    assert _Eutils.calls[0][0] == "429" and _Eutils.calls[1][0] == "esearch"
    assert 7.0 in waits and 10.0 not in waits  # Retry-After used, not the default
    assert all(c[1]["email"] == ["someone@example.org"] and c[1]["tool"] == ["algae_api_jobs"]
               for c in _Eutils.calls[1:])


def test_gather_keeps_finished_blocks_when_ncbi_fails(eutils, tmp_path, monkeypatch):
    monkeypatch.setattr(eutils, "BLOCK", 1)
    real = eutils.Eutils.search_fetch
    seen = []

    def flaky(self, db, term, **kw):
        seen.append(db)
        if len(seen) > 2:  # the second block's BioSample lookup fails
            raise eutils.FetchError("down")
        return real(self, db, term, **kw)
    monkeypatch.setattr(eutils.Eutils, "search_fetch", flaky)
    out = tmp_path / "o"
    assert eutils.main(["--table", str(_table(tmp_path)), "--runs", "all", "--out", str(out),
                        "--pause", "0"]) == 1
    assert sorted(p.name for p in out.glob("*.md")) == ["SRR1.md"]


class _Down(_Eutils):
    """Answers 503 with no Retry-After twice, then like _Eutils."""
    down = 2

    def do_POST(self):
        if _Down.down:
            _Down.down -= 1
            self.rfile.read(int(self.headers["Content-Length"]))
            self.send_response(503)
            self.end_headers()
            return
        super().do_POST()


def test_gather_backs_off_10_then_20_s_on_503(eutils, tmp_path, monkeypatch):
    srv = http.server.HTTPServer(("127.0.0.1", 0), _Down)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    monkeypatch.setattr(eutils, "EUTILS", f"http://127.0.0.1:{srv.server_port}")
    _Down.down = 2
    waits = []
    monkeypatch.setattr(eutils.time, "sleep", waits.append)
    runs = tmp_path / "runs.txt"
    runs.write_text("SRR1\n")
    try:
        assert eutils.main(["--table", str(_table(tmp_path)), "--runs", str(runs), "--out", str(tmp_path / "o")]) == 0
    finally:
        srv.shutdown()
    assert waits[:3] == [0.4, 10.0, 20.0]


def test_cut_off_write_is_fetched_again(eutils, tmp_path, monkeypatch):
    real = Path.write_text

    def cut(self, text, **kw):
        real(self, text[:5], **kw)
        raise KeyboardInterrupt
    out = tmp_path / "o"
    args = ["--table", str(_table(tmp_path)), "--runs", "all", "--out", str(out), "--pause", "0"]
    monkeypatch.setattr(Path, "write_text", cut)
    with pytest.raises(KeyboardInterrupt):
        eutils.main(args)
    monkeypatch.setattr(Path, "write_text", real)
    assert not list(out.glob("*.md"))
