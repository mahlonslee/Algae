#!/usr/bin/env python3
"""Gather step for the API batch jobs: one text file per SRA run, from NCBI.

For each run in a project table (a CSV with at least acc, biosample and bioproject
columns), write <out>/<run>.md holding:
  - the run's row from the table (the numbers the project already has),
  - the source BioSample: title, organism, description and every attribute,
  - the source BioProject: title and description.

That file is the whole input of one batch request, so the model never needs to look
anything up. Nothing here talks to the Claude API and no Claude key is involved.

Standard library only (Python 3.9+), so it runs on the Windows PC as it is:

  py api_jobs\\ncbi_text.py --table api_jobs\\tier5_triage\\tier5_runs.csv ^
      --runs api_jobs\\tier5_triage\\pilot_runs.txt --out api_jobs\\work\\tier5-pilot

--runs takes a text file of run accessions (one per line, # starts a comment) or the
word "all" for every row of the table. Files already written are kept unless --refresh,
so an interrupted fetch can simply be run again.

NCBI's rules for scripts (https://www.ncbi.nlm.nih.gov/home/about/policies/):
  - at most 3 requests a second without an API key, 10 with one: this script pauses
    0.4 s between requests (0.12 s with a key in NCBI_API_KEY);
  - send the tool name and a contact email: set NCBI_EMAIL (required);
  - a series of more than 100 requests runs only at weekends or 9 PM to 5 AM Eastern on
    weekdays: larger fetches at other times stop and say so.
The NCBI key is optional and unrelated to the Claude API key. A 429 or 503 reply waits
for NCBI's Retry-After time (or 10, 20, 40, 80 s) before trying again. Runs are fetched
and written in blocks of 1,000, so an interrupted fetch keeps every finished block.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import http.client
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
# Offline tests only: a stand-in E-utilities server on this machine.
_TEST_BASE = os.environ.get("NCBI_TEST_EUTILS", "")
if _TEST_BASE.startswith(("http://127.0.0.1:", "http://localhost:")):
    EUTILS = _TEST_BASE.rstrip("/")
CHUNK = 100
MAX_DESCRIPTION = 4000  # characters of BioProject description kept per run
MAX_ATTR = 600          # characters per BioSample attribute value


class FetchError(RuntimeError):
    pass


class Eutils:
    """Minimal E-utilities client: POST, polite pause, retries with back-off."""

    def __init__(self, base: str = EUTILS, api_key: str | None = None, pause: float | None = None,
                 retries: int = 4, timeout: float = 60, email: str | None = None):
        self.base = base.rstrip("/")
        self.api_key = api_key
        self.email = email
        self.pause = (0.12 if api_key else 0.4) if pause is None else pause
        self.retries = retries
        self.timeout = timeout

    def get(self, tool: str, **params) -> bytes:
        params = {k: v for k, v in params.items() if v is not None}
        params.setdefault("tool", "algae_api_jobs")
        if self.email:
            params.setdefault("email", self.email)
        if self.api_key:
            params["api_key"] = self.api_key
        data = urllib.parse.urlencode(params).encode()
        url = f"{self.base}/{tool}.fcgi"
        last = None
        retry_after = 0.0
        for attempt in range(self.retries + 1):
            if self.pause:
                time.sleep(max(retry_after, self.pause * (1 + 2 * attempt)))
            retry_after = 0.0
            try:
                with urllib.request.urlopen(urllib.request.Request(url, data=data), timeout=self.timeout) as r:
                    return r.read()
            except urllib.error.HTTPError as exc:
                last = exc
                if exc.code in (429, 503):   # NCBI busy: its Retry-After, else 10, 20, 40, 80 s
                    retry_after = _retry_after(exc, 10.0 * 2 ** attempt)
                elif exc.code < 500:
                    break
            # OSError covers URLError, socket.timeout (Python 3.9) and ConnectionError
            except (OSError, http.client.HTTPException) as exc:
                last = exc
        raise FetchError(f"{url}: {last}")

    def search_fetch(self, db: str, term: str, **fetch) -> bytes:
        j = json.loads(self.get("esearch", db=db, term=term, usehistory="y", retmode="json", retmax="0"))
        r = j.get("esearchresult", {})
        if "ERROR" in r or "count" not in r:
            raise FetchError(f"esearch {db}: {r.get('ERROR') or j}")
        n = int(r["count"] or 0)
        if n == 0:
            return b""
        # history fetches return only 20 records unless retmax is given
        return self.get("efetch", db=db, WebEnv=r["webenv"], query_key=r["querykey"], retstart="0",
                        retmax=str(n), **fetch)


def _retry_after(exc: urllib.error.HTTPError, default: float) -> float:
    try:
        return min(300.0, float(exc.headers.get("Retry-After") or default))
    except (TypeError, ValueError):
        return default


def off_peak(now: datetime.datetime | None = None) -> bool:
    """NCBI's window for series of more than 100 requests: weekends, or 9 PM to 5 AM US Eastern."""
    try:
        from zoneinfo import ZoneInfo
        et = (now or datetime.datetime.now(datetime.timezone.utc)).astimezone(ZoneInfo("America/New_York"))
    except Exception:   # no tz database (Windows without tzdata): EST, one hour cautious in summer
        et = (now or datetime.datetime.now(datetime.timezone.utc)).astimezone(
            datetime.timezone(datetime.timedelta(hours=-5)))
    return et.weekday() >= 5 or et.hour >= 21 or et.hour < 5


def estimate_requests(n_biosamples: int, n_bioprojects: int) -> int:
    """esearch + efetch per chunk of CHUNK accessions, for both databases."""
    return 2 * (-(-n_biosamples // CHUNK)) + 2 * (-(-n_bioprojects // CHUNK))


BLOCK = 1000  # runs fetched and written together


def _chunks(xs: list[str], n: int):
    for i in range(0, len(xs), n):
        yield xs[i:i + n]


def _clip(s: str, n: int) -> str:
    s = " ".join((s or "").split())
    return s if len(s) <= n else s[: n - 3] + "..."


# --------------------------------------------------------------------------- BioSample

def parse_biosamples(xml: bytes) -> dict[str, dict]:
    """accession -> {title, organism, description, attributes: [(name, value)]}"""
    out: dict[str, dict] = {}
    if not xml.strip():
        return out
    root = ET.fromstring(xml)
    for bs in root.iter("BioSample"):
        acc = bs.get("accession", "")
        ids = [i.text.strip() for i in bs.iter("Id") if i.text and i.text.strip()]
        org = bs.find("Description/Organism")
        organism = ""
        if org is not None:
            organism = org.get("taxonomy_name") or (org.findtext("OrganismName") or "")
        paras = [p.text.strip() for p in bs.iter("Paragraph") if p.text and p.text.strip()]
        attrs = []
        for a in bs.iter("Attribute"):
            name = a.get("harmonized_name") or a.get("attribute_name") or ""
            val = (a.text or "").strip()
            if name and val:
                attrs.append((name, _clip(val, MAX_ATTR)))
        rec = {"title": (bs.findtext("Description/Title") or "").strip(), "organism": organism,
               "description": _clip(" ".join(paras), MAX_DESCRIPTION), "attributes": attrs}
        for key in [acc] + ids:  # SAMEA records are found by their SAMEA id or their ERS alias
            if key:
                out.setdefault(key, rec)
    return out


def fetch_biosamples(eu: Eutils, accs: list[str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for part in _chunks(sorted({a for a in accs if a}), CHUNK):
        xml = eu.search_fetch("biosample", " OR ".join(f"{a}[accn]" for a in part), retmode="xml")
        out.update(parse_biosamples(xml))
    return out


# --------------------------------------------------------------------------- BioProject

def parse_bioprojects(xml: bytes) -> dict[str, dict]:
    """accession -> {title, name, description}"""
    out: dict[str, dict] = {}
    if not xml.strip():
        return out
    root = ET.fromstring(xml)
    for doc in root.iter("DocumentSummary"):
        arch = doc.find(".//ProjectID/ArchiveID")
        acc = arch.get("accession", "") if arch is not None else ""
        descr = doc.find(".//ProjectDescr")
        if not acc or descr is None:
            continue
        out[acc] = {"title": (descr.findtext("Title") or "").strip(),
                    "name": (descr.findtext("Name") or "").strip(),
                    "description": _clip(descr.findtext("Description") or "", MAX_DESCRIPTION)}
    return out


def fetch_bioprojects(eu: Eutils, accs: list[str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for part in _chunks(sorted({a for a in accs if a}), CHUNK):
        xml = eu.search_fetch("bioproject", " OR ".join(f"{a}[PRJA]" for a in part), retmode="xml")
        out.update(parse_bioprojects(xml))
    return out


# --------------------------------------------------------------------------- output

def render(row: dict, bs: dict | None, bp: dict | None, table_columns: list[str]) -> str:
    lines = [f"# Run {row['acc']}", "", "## Project table row", ""]
    for c in table_columns:
        v = (row.get(c) or "").strip()
        if v:
            lines.append(f"- {c}: {v}")
    lines += ["", f"## Source BioSample {row.get('biosample') or '(none listed)'}", ""]
    if bs:
        lines.append(f"- title: {bs['title'] or '(none)'}")
        lines.append(f"- organism: {bs['organism'] or '(none)'}")
        if bs["description"]:
            lines.append(f"- description: {bs['description']}")
        lines += ["", "Attributes:", ""]
        lines += [f"- {n}: {v}" for n, v in bs["attributes"]] or ["- (none)"]
    else:
        lines.append("(not found at NCBI)")
    lines += ["", f"## Source BioProject {row.get('bioproject') or '(none listed)'}", ""]
    if bp:
        lines.append(f"- title: {bp['title'] or bp['name'] or '(none)'}")
        lines.append(f"- description: {bp['description'] or '(none)'}")
    else:
        lines.append("(not found at NCBI)")
    return "\n".join(lines) + "\n"


def read_runs(spec: str) -> list[str] | None:
    if spec == "all":
        return None
    runs = []
    for ln in Path(spec).read_text(encoding="utf-8").splitlines():
        ln = ln.split("#", 1)[0].strip()
        if ln:
            runs.append(ln.split()[0])
    return runs


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--table", required=True, type=Path, help="CSV with acc, biosample, bioproject columns")
    p.add_argument("--runs", required=True, help='file of run accessions, or "all"')
    p.add_argument("--out", required=True, type=Path, help="folder for one <run>.md per run")
    p.add_argument("--columns", help="comma-separated table columns to copy into each file (default: all)")
    p.add_argument("--refresh", action="store_true", help="rewrite files that already exist")
    p.add_argument("--allow-missing-bioproject", action="store_true",
                   help="write runs whose BioProject is not found (default: leave them for a retry)")
    p.add_argument("--pause", type=float, help=argparse.SUPPRESS)
    p.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                   help="contact email sent to NCBI with every request (default: NCBI_EMAIL)")
    a = p.parse_args(argv)

    with open(a.table, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    for need in ("acc", "biosample", "bioproject"):
        if rows and need not in rows[0]:
            print(f"error: {a.table} has no '{need}' column", file=sys.stderr)
            return 2
    by_acc = {r["acc"]: r for r in rows}
    wanted = read_runs(a.runs)
    if wanted is None:
        wanted = [r["acc"] for r in rows]
    missing = [r for r in wanted if r not in by_acc]
    if missing:
        print(f"error: not in {a.table}: {', '.join(missing[:10])}", file=sys.stderr)
        return 2
    cols = [c.strip() for c in a.columns.split(",")] if a.columns else list(rows[0].keys())

    a.out.mkdir(parents=True, exist_ok=True)
    todo = [r for r in wanted if a.refresh or not (a.out / f"{r}.md").exists()]
    print(f"{len(wanted)} runs, {len(wanted) - len(todo)} already written, {len(todo)} to fetch")
    if not todo:
        return 0
    if not a.email and not EUTILS.startswith("http://"):
        print("error: NCBI asks scripts to send a contact email: set NCBI_EMAIL or pass --email",
              file=sys.stderr)
        return 2
    n_req = estimate_requests(len({by_acc[r]["biosample"] for r in todo if by_acc[r]["biosample"]}),
                              len({by_acc[r]["bioproject"] for r in todo if by_acc[r]["bioproject"]}))
    if n_req > 100 and not off_peak():
        print(f"error: this fetch needs about {n_req} NCBI requests; NCBI asks for series of more than "
              "100 to run at weekends or between 9 PM and 5 AM US Eastern on weekdays. Run it again then.",
              file=sys.stderr)
        return 3
    eu = Eutils(EUTILS, os.environ.get("NCBI_API_KEY") or None, pause=a.pause, email=a.email)
    written, no_bs, no_bp, no_bp_written = 0, [], [], 0
    for start in range(0, len(todo), BLOCK):
        block = todo[start:start + BLOCK]
        try:
            bs = fetch_biosamples(eu, [by_acc[r]["biosample"] for r in block])
            bp = fetch_bioprojects(eu, [by_acc[r]["bioproject"] for r in block])
        except (FetchError, ET.ParseError, json.JSONDecodeError, ValueError) as exc:
            print(f"error: NCBI lookup failed: {exc}", file=sys.stderr)
            if written:
                print(f"{written} files were written before the error; run again to fetch the rest",
                      file=sys.stderr)
            return 1
        for r in block:
            row = by_acc[r]
            s, j = bs.get(row["biosample"]), bp.get(row["bioproject"])
            if s is None:
                no_bs.append(r)  # not written, so the next run tries it again
                continue
            if j is None and (row.get("bioproject") or "").strip():
                if not a.allow_missing_bioproject:
                    no_bp.append(r)  # likewise left for a retry
                    continue
                no_bp_written += 1
            tmp = a.out / f"{r}.md.tmp"     # an existing .md counts as done, so it must be whole
            tmp.write_text(render(row, s, j, cols), encoding="utf-8")
            os.replace(tmp, a.out / f"{r}.md")
            written += 1
        if len(todo) > BLOCK:
            print(f"  {min(start + BLOCK, len(todo))} of {len(todo)} runs looked up, {written} written", flush=True)
    print(f"wrote {written} files to {a.out}"
          + (f"; {no_bp_written} without BioProject text" if no_bp_written else ""))
    for what, lst in (("BioSample", no_bs), ("BioProject", no_bp)):
        if lst:
            print(f"warning: {what} not found for {len(lst)} run(s), no file written (run again to retry"
                  + (", or add --allow-missing-bioproject" if what == "BioProject" else "")
                  + f"): {', '.join(lst[:20])}" + (" ..." if len(lst) > 20 else ""), file=sys.stderr)
    if not written:
        print("error: no BioSample was found at all; check the network or NCBI status", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
