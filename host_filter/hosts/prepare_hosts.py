"""Download, check and sketch the host reference genomes, then fill [host] in pilot.toml.

    python prepare_hosts.py plan
    python prepare_hosts.py run --db "D:\\Algae_Data\\db\\host" --config "C:\\LLM Projects\\Algae_ID\\pilot_runner\\pilot.toml" --threads 24
    python prepare_hosts.py config --db "D:\\Algae_Data\\db\\host" --config "...\\pilot.toml"

`hosts.csv` lists the genomes (with the NCBI accession, file size and MD5 of each);
`job_hosts.csv` says which hosts each shortlist run is screened against, on top of
human, which is screened in every job.

`run` does, for each genome it needs and skipping whatever is already done:
  1. download <accession>_<assembly>_genomic.fna.gz from the NCBI FTP site over HTTPS,
     resuming a cut-off download, and check its MD5;
  2. for a host with `checks` (algal symbionts), sketch those algae and screen the
     host reference against them: host contigs that are really the alga are written
     to <host>.exclude.txt and left out of the host sketch, so the screen can never
     remove the alga the pilot is looking for;
  3. sketch the host with `python -m host_filter build` into <db>\\<host>.hsk;
  4. with --config, write the [host] tables of pilot.toml (a backup is kept).

Pure standard library, Python 3.9 or newer (the pilot.toml step needs 3.11 for
tomllib). Paths may contain spaces. Safe to stop and start again at any point.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import http.client
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "src"                       # host_filter package
FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/all"
NAME_RE = re.compile(r"^[a-z0-9_]+$")
CHUNK = 1 << 20
USER_AGENT = "algae-host-prep/1.0 (python urllib)"


class PrepError(RuntimeError):
    pass


# ---------------------------------------------------------------- manifest

def load_hosts(path: Path = HERE / "hosts.csv") -> dict:
    hosts = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:     # Excel adds a BOM
        for row in csv.DictReader(fh):
            name = row["name"].strip()
            if not NAME_RE.match(name):
                raise PrepError(f"{path.name}: host name {name!r} must be lower case letters, digits and _")
            if name in hosts:
                raise PrepError(f"{path.name}: {name} listed twice")
            if row["role"] not in ("host", "check"):
                raise PrepError(f"{path.name}: {name}: role must be host or check")
            row["checks"] = [c for c in row["checks"].split(";") if c.strip()]
            row["file_bytes"] = int(row["file_bytes"] or 0)
            row["default"] = row["default"].strip().lower() == "yes"
            hosts[name] = row
    for name, h in hosts.items():
        for c in h["checks"]:
            if c not in hosts or hosts[c]["role"] != "check":
                raise PrepError(f"{path.name}: {name} checks {c!r}, which is not a role=check row")
        if h["default"] and h["role"] != "host":
            raise PrepError(f"{path.name}: {name} is default but not a host")
    return hosts


def load_jobs(hosts: dict, path: Path = HERE / "job_hosts.csv") -> dict:
    """job -> list of host names (default hosts not included)."""
    jobs = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:     # Excel adds a BOM
        for row in csv.DictReader(fh):
            job = row["job"].strip()
            if job in jobs:
                raise PrepError(f"{path.name}: job {job} listed twice")
            names = [h.strip() for h in row["hosts"].split(";") if h.strip()]
            for n in names:
                if n not in hosts or hosts[n]["role"] != "host":
                    raise PrepError(f"{path.name}: job {job}: {n!r} is not a host in hosts.csv")
            jobs[job] = names
    return jobs


def needed(hosts: dict, jobs: dict, only=None) -> list[str]:
    """Host names to prepare: the defaults and every host a job uses (or just `only`)."""
    if only:
        bad = [n for n in only if n not in hosts or hosts[n]["role"] != "host"]
        if bad:
            raise PrepError(f"not hosts in hosts.csv: {', '.join(bad)}")
        names = list(only)
    else:
        names = [n for n, h in hosts.items() if h["default"]]
        for hs in jobs.values():
            names += hs
    return list(dict.fromkeys(names))


def coverage(jobs: dict, shortlists) -> list[str]:
    """Runs of the given shortlist CSVs (column acc) that job_hosts.csv does not mention."""
    missing = []
    for sl in shortlists:
        with open(sl, newline="", encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh):
                acc = (row.get("acc") or row.get("run") or "").strip()
                if acc and acc not in jobs:
                    missing.append(acc)
    return missing


# ---------------------------------------------------------------- download

def ftp_url(h: dict) -> str:
    acc = h["accession"]
    digits = acc[4:13]
    return (f"{FTP}/{acc[:3]}/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/"
            f"{h['assembly_dir']}/{h['assembly_dir']}_genomic.fna.gz")


def genome_path(db: Path, h: dict) -> Path:
    return db / "genomes" / f"{h['assembly_dir']}_genomic.fna.gz"


def md5_of(path: Path) -> str:
    m = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            m.update(block)
    return m.hexdigest()


def _open(url: str, start: int = 0, timeout: float = 60):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    if start:
        req.add_header("Range", f"bytes={start}-")
    return urllib.request.urlopen(req, timeout=timeout)


def live_md5(url: str) -> str:
    """The MD5 NCBI publishes now for this file, or '' if md5checksums.txt is unreachable."""
    folder, fname = url.rsplit("/", 1)
    try:
        with _open(folder + "/md5checksums.txt", timeout=60) as r:
            for line in r.read().decode("utf-8", "replace").splitlines():
                parts = line.split()
                if len(parts) == 2 and parts[1].lstrip("./") == fname:
                    return parts[0].lower()
    except (urllib.error.URLError, OSError, http.client.HTTPException):
        pass
    return ""


def _total_from_range(value) -> int | None:
    """N from a Content-Range header 'bytes a-b/N' or 'bytes */N'."""
    m = re.search(r"/(\d+)\s*$", value or "")
    return int(m.group(1)) if m else None


def fetch(url: str, dest: Path, size: int = 0, retries: int = 8, log=print, sleep=time.sleep) -> None:
    """Download url to dest through dest.part, resuming after a dropped connection.

    The server's own length is the truth (Content-Range or Content-Length); `size`, from
    hosts.csv, is only used for progress when the server gives none. `retries` counts
    attempts in a row that got no data, so a long download on flaky Wi-Fi keeps going."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    failures = 0
    while True:
        have = part.stat().st_size if part.exists() else 0
        err = None
        try:
            with _open(url, have) as r:
                status = getattr(r, "status", 200)
                if have and status == 206:
                    mode, got = "ab", have
                    total = _total_from_range(r.headers.get("Content-Range")) or 0
                else:
                    if have:
                        log(f"    server ignored the resume request; starting {dest.name} again")
                    mode, got = "wb", 0
                    total = int(r.headers.get("Content-Length") or 0)
                shown = total or size
                last = time.monotonic()
                with open(part, mode) as out:
                    while True:
                        block = r.read(CHUNK)
                        if not block:
                            break
                        out.write(block)
                        got += len(block)
                        if time.monotonic() - last > 5:
                            pct = f" ({min(got / shown, 1):.0%})" if shown else ""
                            log(f"    {dest.name}: {got / 1e6:,.0f} MB{pct}")
                            last = time.monotonic()
            if total and got < total:
                raise OSError(f"connection closed at {got:,} of {total:,} bytes")
            if total and got > total:
                part.unlink()
                raise OSError(f"got {got:,} bytes but the server said {total:,}; starting again")
            part.replace(dest)
            return
        except urllib.error.HTTPError as exc:
            if exc.code == 416:                 # nothing left after `have` bytes
                n = _total_from_range(exc.headers.get("Content-Range") if exc.headers else None)
                if n is not None and have == n:
                    part.replace(dest)
                    return
                part.unlink(missing_ok=True)    # longer than the file, or unknown: start again
                err = exc
            elif exc.code in (403, 404, 410):
                raise PrepError(f"{url}: HTTP {exc.code}. The assembly may have been replaced; "
                                "look it up on NCBI and update hosts.csv") from exc
            else:
                err = exc
        except (urllib.error.URLError, OSError, http.client.HTTPException) as exc:
            err = exc
        if part.exists() and part.stat().st_size > have:
            failures = 0                        # this attempt made progress
        failures += 1
        if failures > retries:
            raise PrepError(f"{url}: {err} ({retries} retries in a row got nothing; "
                            "run again to resume)")
        wait = min(300, 10 * 2 ** (failures - 1))
        log(f"    download interrupted ({err}); retrying in {wait} s")
        sleep(wait)


def download(db: Path, h: dict, log=print) -> Path:
    dest = genome_path(db, h)
    ok_mark = dest.with_name(dest.name + ".md5ok")
    if dest.exists() and ok_mark.exists() and ok_mark.read_text().strip() == h["md5"]:
        return dest
    url = ftp_url(h)
    for attempt in (1, 2):
        if not dest.exists():
            log(f"  downloading {h['name']} ({h['accession']}, {h['file_bytes'] / 1e6:,.0f} MB)")
            fetch(url, dest, h["file_bytes"], log=log)
        got = md5_of(dest)
        if got == h["md5"]:
            ok_mark.write_text(got + "\n")
            return dest
        live = live_md5(url)
        if live and got == live:
            log(f"  note: {dest.name} matches NCBI's current MD5 {live}, not the one in hosts.csv "
                f"({h['md5']}); NCBI has updated the file. Using it; update hosts.csv.")
            ok_mark.write_text(h["md5"] + "\n")
            return dest
        log(f"  {dest.name}: MD5 {got} does not match {h['md5']}; deleting it"
            + (" and downloading again" if attempt == 1 else ""))
        dest.unlink()
    raise PrepError(f"{dest.name}: MD5 still wrong after a fresh download")


# ---------------------------------------------------------------- sketching

def host_filter(args: list[str], log=print) -> None:
    env = dict(os.environ)
    env["PYTHONPATH"] = str(SRC) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    cmd = [sys.executable, "-m", "host_filter"] + args
    log("    " + subprocess.list2cmdline(cmd))
    res = subprocess.run(cmd, env=env, check=False)
    if res.returncode:
        raise PrepError(f"host_filter {args[0]} failed (exit code {res.returncode})")


def _fresh(out: Path, inputs) -> bool:
    return out.exists() and all(out.stat().st_mtime >= p.stat().st_mtime for p in inputs if p.exists())


def _first_line(path: Path) -> str:
    try:
        with open(path, encoding="utf-8-sig") as fh:      # the list may be edited by hand
            return fh.readline().rstrip("\n")
    except OSError:
        return ""


def symbiont_check(db: Path, h: dict, hosts: dict, threads: int, min_containment: float = 0.3,
                   min_hits: int = 3, log=print) -> Path:
    """Screen the host reference against its algal symbionts; write <host>.exclude.txt.

    The first line of the exclude file records the checks and thresholds used, so a change
    to either in hosts.csv or pilot.toml makes the check run again."""
    chk = db / "symbiont_check"
    chk.mkdir(parents=True, exist_ok=True)
    ref = genome_path(db, h)
    sketches = []
    for c in h["checks"]:
        cg = download(db, hosts[c], log)
        sk = chk / f"{c}.hsk"
        if not _fresh(sk, [cg]):
            log(f"  sketching symbiont {c}")
            host_filter(["build", "--fasta", str(cg), "--name", c, "--out", str(sk),
                         "--threads", str(threads)], log)
        sketches.append(sk)
    table = chk / f"{h['name']}.vs_symbionts.tsv"
    exclude = db / f"{h['name']}.exclude.txt"
    header = (f"# {h['name']} ({h['accession']}) contigs matching {', '.join(h['checks'])} "
              f"(min_containment={min_containment}, min_hits={min_hits}); left out of {h['name']}.hsk")
    if _fresh(exclude, [ref, *sketches]) and table.exists() and _first_line(exclude) == header:
        return exclude
    log(f"  screening {h['name']} reference against {', '.join(h['checks'])}")
    host_filter(["screen", "--contigs", str(ref), "--sketch", *map(str, sketches),
                 "--out", str(table), "--threads", str(threads),
                 "--min-containment", str(min_containment), "--min-hits", str(min_hits)], log)
    ids, bp, total = [], 0, 0
    with open(table, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            total += int(row["length"])
            if row["call"] == "host":           # "host" here means: matches the symbiont
                ids.append((row["contig"], row["host"], row["containment"], row["length"]))
                bp += int(row["length"])
    content = header + "\n" + "".join(f"{cid}\t{sym}\tcontainment={cont}\tlength={length}\n"
                                      for cid, sym, cont, length in ids)
    tmp = exclude.with_name(exclude.name + ".tmp")
    tmp.write_text(content, encoding="utf-8")
    tmp.replace(exclude)        # the host sketch is rebuilt only if the list of ids changed
    share = bp / total if total else 0
    log(f"  {len(ids):,} {h['name']} contigs ({bp / 1e6:,.2f} Mb, {share:.2%} of the assembly) "
        f"match a symbiont and are left out")
    if share > 0.05:
        log(f"  WARNING: {share:.1%} of the {h['name']} reference looks like algal symbiont. "
            "Check that the accession in hosts.csv really is the host.")
    return exclude


def _sketch_inputs(h: dict, exclude, checks=()) -> str:
    """What a host sketch was built from: the genome's MD5, the excluded contig ids and the
    algae whose shared k-mers were left out."""
    ids = ""
    if exclude:
        lines = exclude.read_text(encoding="utf-8-sig").splitlines()
        ids = "".join(sorted(l.split("\t")[0] + "\n" for l in lines if l.strip() and not l.startswith("#")))
    return (f"genome_md5={h['md5']} exclude_sha1={hashlib.sha1(ids.encode()).hexdigest()}"
            + (f" subtract={','.join(c['md5'] for c in checks)}" if checks else "") + "\n")


def build_host(db: Path, h: dict, hosts: dict, threads: int, skip_checks: bool,
               min_containment: float = 0.3, min_hits: int = 3, log=print) -> Path:
    ref = download(db, h, log)
    exclude = None
    if h["checks"] and not skip_checks:
        exclude = symbiont_check(db, h, hosts, threads, min_containment, min_hits, log)
    out = db / f"{h['name']}.hsk"
    stamp = out.with_name(out.name + ".inputs")
    want = _sketch_inputs(h, exclude, [hosts[c] for c in h["checks"]] if exclude else ())
    if out.exists() and stamp.exists() and stamp.read_text(encoding="utf-8") == want:
        log(f"  {out.name} is up to date")
        return out
    log(f"  sketching {h['name']} ({h['genome_mb']} Mb)")
    args = ["build", "--fasta", str(ref), "--name", h["name"], "--out", str(out),
            "--threads", str(threads)]
    if exclude:
        args += ["--exclude", str(exclude)]
        args += ["--subtract"] + [str(db / "symbiont_check" / f"{c}.hsk") for c in h["checks"]]
    stamp.unlink(missing_ok=True)
    host_filter(args, log)
    stamp.write_text(want, encoding="utf-8")
    return out


# ---------------------------------------------------------------- pilot.toml

HEADER_RE = re.compile(r"^\s*\[")
HOST_TABLE_RE = re.compile(r"^\s*\[\s*host\s*(\.[^\]]*)?\]\s*(#.*)?$")
PILOT_SRC = HERE.parent.parent / "pilot_runner" / "src"


def toml_str(s: str) -> str:
    """A TOML string; literal (single-quoted) so Windows backslashes stay as they are."""
    if "'" not in s and "\n" not in s and s.isprintable():
        return f"'{s}'"
    return json.dumps(s, ensure_ascii=False)    # a JSON string is a valid TOML basic string


def toml_list(items) -> str:
    return "[" + ", ".join(json.dumps(x, ensure_ascii=False) for x in items) + "]"


def host_block(sketches: dict, default: list, by_job: dict, by_habitat: dict,
               min_containment, min_hits) -> str:
    q = lambda k: json.dumps(k, ensure_ascii=False)     # noqa: E731
    lines = [
        "[host]",
        "# Written by host_filter/hosts/prepare_hosts.py; run it again to refresh these tables.",
        "# Host-genome screen before the eukaryote check (host_filter, see host_filter/README.md).",
        f"default = {toml_list(default)}",
        f"min_containment = {min_containment}",
        f"min_hits = {min_hits}",
        "",
        "[host.sketches]",
    ]
    lines += [f"{q(n)} = {toml_str(p)}" for n, p in sketches.items()]
    lines += ["", "[host.by_habitat]"]
    lines += [f"{q(k)} = {toml_list(v)}" for k, v in by_habitat.items()]
    lines += ["", "[host.by_job]"]
    lines += [f"{q(k)} = {toml_list(v)}" for k, v in by_job.items()]
    return "\n".join(lines) + "\n"


def _is_comment(line: str) -> bool:
    return line.lstrip().startswith("#")


def replace_host_tables(text: str, block: str) -> str:
    """Remove every [host] / [host.*] table and put `block` where the first one was.

    Comment lines written directly above the next (non-host) table, after a blank line,
    belong to that table and are kept. Line endings follow the file's own."""
    nl = "\r\n" if "\r\n" in text else "\n"
    block = block.replace("\n", nl)
    out, at, skipping, skipped = [], None, False, []
    for line in text.splitlines(keepends=True):
        if HEADER_RE.match(line):
            is_host = bool(HOST_TABLE_RE.match(line))
            if skipping and not is_host:
                keep = []
                i = len(skipped)
                while i and _is_comment(skipped[i - 1]):
                    i -= 1
                if i < len(skipped) and (i == 0 or not skipped[i - 1].strip()):
                    keep = skipped[i:]
                out.extend(keep)
            skipping, skipped = is_host, []
            if skipping and at is None:
                at = len(out)
        if skipping:
            skipped.append(line)
        else:
            out.append(line)
    if at is None:
        if out and not out[-1].endswith("\n"):
            out[-1] += nl
        out.append(nl)
        at = len(out)
    elif at > 0 and out[at - 1].strip():
        block = nl + block
    after = "".join(out[at:]).lstrip("\r\n")
    return "".join(out[:at]) + block + (nl + after if after else "")


def _pilot_check(data: dict):
    """pilot_runner's own validation of a parsed pilot.toml, or None if it cannot be imported."""
    if PILOT_SRC.is_dir() and str(PILOT_SRC) not in sys.path:
        sys.path.append(str(PILOT_SRC))
    try:
        from pilot_runner.config import ConfigError, config_from_dict
    except ImportError:
        return None
    try:
        config_from_dict(data)
        return ""
    except (ConfigError, ValueError, TypeError, KeyError) as exc:
        return str(exc) or exc.__class__.__name__


def config_thresholds(config) -> tuple:
    """[host] min_containment and min_hits from pilot.toml, or the defaults."""
    try:
        import tomllib
        h = tomllib.loads(Path(config).read_text(encoding="utf-8")).get("host", {})
        return h.get("min_containment", 0.3), h.get("min_hits", 3)
    except (ImportError, OSError, ValueError):
        return 0.3, 3


def write_config(config: Path, db: Path, hosts: dict, jobs: dict, log=print) -> dict:
    try:
        import tomllib
    except ImportError as exc:      # Python 3.10 or older
        raise PrepError("writing pilot.toml needs Python 3.11 or newer (tomllib)") from exc
    db = Path(db).resolve()
    with open(config, encoding="utf-8", newline="") as fh:     # keep \r\n as it is
        text = fh.read()
    try:
        old_data = tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        raise PrepError(f"{config} does not parse as TOML ({exc}); fix it first") from exc
    cur = old_data.get("host", {})
    ours = {n for n, h in hosts.items() if h["role"] == "host"}
    have = {n for n in ours if (db / f"{n}.hsk").exists()}

    sketches = {}
    for n, p in cur.get("sketches", {}).items():
        if n not in ours or n not in have:
            sketches[n] = p                     # the user's own, or one of ours not in this --db
            if n in ours and not Path(p).exists():
                log(f"  WARNING: keeping [host.sketches] {n} = {p}, but that file does not exist "
                    f"and {db} has no {n}.hsk either")
    for n in sorted(have, key=list(hosts).index):
        sketches[n] = str(db / f"{n}.hsk")
    default = [n for n in cur.get("default", []) if n in sketches]
    default += [n for n, h in hosts.items() if h["default"] and n in sketches and n not in default]
    for n, h in hosts.items():
        if h["default"] and n not in sketches:
            log(f"  WARNING: {n} is not sketched in {db}, so it is not screened in every job yet")

    by_job, missing = {}, {}
    for job, names in cur.get("by_job", {}).items():
        if job not in jobs:                     # the user's own rows (e.g. co-assemblies)
            use = [n for n in names if n in sketches]
            if use != names:
                log(f"  WARNING: [host.by_job] {job}: no sketch for "
                    f"{[n for n in names if n not in sketches]}; left out")
            if use:
                by_job[job] = use
    for job, names in jobs.items():
        use = [n for n in names if n in sketches]
        use += [n for n in cur.get("by_job", {}).get(job, []) if n in sketches and n not in use]
        for n in names:
            if n not in sketches:
                missing.setdefault(n, []).append(job)
        if use:
            by_job[job] = use
    by_habitat = {k: [n for n in v if n in sketches] for k, v in cur.get("by_habitat", {}).items()}
    block = host_block(sketches, default, by_job, by_habitat,
                       cur.get("min_containment", 0.3), cur.get("min_hits", 3))
    new = replace_host_tables(text, block)
    try:
        new_data = tomllib.loads(new)           # never write a file that does not parse
    except tomllib.TOMLDecodeError as exc:
        raise PrepError(f"could not rewrite [host] in {config} safely ({exc}); "
                        "edit the [host] tables by hand") from exc
    parsed = new_data["host"]
    if parsed["sketches"] != sketches or parsed["by_job"] != by_job or parsed["default"] != default:
        raise PrepError(f"could not rewrite [host] in {config} safely; edit the [host] tables by hand")
    rest_old = {k: v for k, v in old_data.items() if k != "host"}
    rest_new = {k: v for k, v in new_data.items() if k != "host"}
    if rest_old != rest_new:
        raise PrepError(f"rewriting [host] would change other settings of {config}; "
                        "edit the [host] tables by hand")
    problem = _pilot_check(new_data)
    if problem and _pilot_check(old_data) != problem:
        raise PrepError(f"the pilot runner would reject the new [host] tables: {problem}")
    if new != text:
        backup = config.with_name(config.name + time.strftime(".%Y%m%d-%H%M%S.bak"))
        shutil.copy2(config, backup)
        tmp = config.with_name(config.name + ".tmp")
        with open(tmp, "w", encoding="utf-8", newline="") as fh:
            fh.write(new)
        try:
            tmp.replace(config)
        except OSError as exc:
            raise PrepError(f"could not replace {config} ({exc}); is it open in an editor? "
                            f"The new version is in {tmp.name}") from exc
        log(f"wrote [host] in {config} (backup: {backup.name})")
    else:
        log(f"[host] in {config} is already up to date")
    log(f"  {len(sketches)} sketches, default {default}, {len(by_job)} jobs with extra hosts")
    for n, js in missing.items():
        log(f"  not yet sketched: {n} (used by {len(js)} job(s)); run `run` to add it")
    return parsed


# ---------------------------------------------------------------- commands

def cmd_plan(args, hosts, jobs) -> int:
    names = needed(hosts, jobs, args.only)
    checks = list(dict.fromkeys(c for n in names for c in hosts[n]["checks"]))
    db = Path(args.db)
    total = 0                       # still to download
    print(f"{'genome':30} {'role':6} {'accession':16} {'download':>9}  status")
    for n in names + checks:
        h = hosts[n]
        g = genome_path(db, h)
        status = ("sketched" if (db / f"{n}.hsk").exists() else "downloaded" if g.exists() else "to do") \
            if h["role"] == "host" else ("downloaded" if g.exists() else "to do")
        print(f"{n:30} {h['role']:6} {h['accession']:16} {h['file_bytes'] / 1e6:8,.0f}M  {status}")
        if not g.exists():
            total += h["file_bytes"]
    print(f"\n{len(names)} hosts, {len(checks)} symbiont checks, {total / 1e9:.2f} GB still to download")
    users = {}
    for job, hs in jobs.items():
        for n in hs:
            users.setdefault(n, []).append(job)
    for n in names:
        if not hosts[n]["default"]:
            print(f"  {n}: {', '.join(users.get(n, [])) or '(--only)'}")
    if args.shortlist:
        miss = coverage(jobs, args.shortlist)
        print(f"\nshortlist runs not in job_hosts.csv (screened against the default hosts only): "
              f"{', '.join(miss) if miss else 'none'}")
    return 0


def cmd_run(args, hosts, jobs) -> int:
    db = Path(args.db).resolve()
    db.mkdir(parents=True, exist_ok=True)
    names = needed(hosts, jobs, args.only)
    if args.config:                         # fail now, not after hours of downloads
        if not Path(args.config).is_file():
            raise PrepError(f"--config {args.config}: no such file")
        try:
            import tomllib  # noqa: F401
        except ImportError as exc:
            raise PrepError("--config needs Python 3.11 or newer (tomllib)") from exc
    mc, mh = config_thresholds(args.config) if args.config else (0.3, 3)
    if args.min_containment is not None:
        mc = args.min_containment
    if args.min_hits is not None:
        mh = args.min_hits
    failed = []
    for n in names:
        print(f"[{n}]", flush=True)
        try:
            build_host(db, hosts[n], hosts, args.threads, args.skip_checks, mc, mh)
        except (PrepError, OSError) as exc:
            print(f"  FAILED: {exc}", flush=True)
            failed.append(n)
    if args.config:
        write_config(Path(args.config), db, hosts, jobs)
    if failed:
        print(f"\nnot finished: {', '.join(failed)}. Run the same command again to retry them.")
        return 1
    print("\nall host sketches ready")
    return 0


def cmd_config(args, hosts, jobs) -> int:
    write_config(Path(args.config), Path(args.db), hosts, jobs)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="prepare_hosts", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--db", default=r"D:\Algae_Data\db\host",
                        help="folder for genomes and sketches (default D:\\Algae_Data\\db\\host)")
    common.add_argument("--hosts", default=str(HERE / "hosts.csv"), help=argparse.SUPPRESS)
    common.add_argument("--jobs", default=str(HERE / "job_hosts.csv"), help=argparse.SUPPRESS)
    p = sub.add_parser("plan", parents=[common], help="list the genomes, sizes and what is done")
    p.add_argument("--only", nargs="+", help="just these hosts")
    p.add_argument("--shortlist", nargs="+", help="shortlist CSV(s) to check job_hosts.csv against")
    r = sub.add_parser("run", parents=[common], help="download, check and sketch; fill pilot.toml")
    r.add_argument("--config", help="pilot.toml to fill in (optional)")
    r.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    r.add_argument("--only", nargs="+", help="just these hosts (default: every host a job uses, plus human)")
    r.add_argument("--min-containment", type=float,
                   help="symbiont check threshold (default: [host] min_containment of --config, else 0.3)")
    r.add_argument("--min-hits", type=int,
                   help="symbiont check threshold (default: [host] min_hits of --config, else 3)")
    r.add_argument("--skip-checks", action="store_true",
                   help="do not screen host references for symbiont contigs (not recommended)")
    c = sub.add_parser("config", parents=[common], help="only fill [host] in pilot.toml from the sketches present")
    c.add_argument("--config", required=True)
    args = ap.parse_args(argv)
    try:
        hosts = load_hosts(Path(args.hosts))
        jobs = load_jobs(hosts, Path(args.jobs))
        return {"plan": cmd_plan, "run": cmd_run, "config": cmd_config}[args.cmd](args, hosts, jobs)
    except (PrepError, OSError) as exc:
        print(f"prepare_hosts: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("\nstopped; run the same command again to carry on", file=sys.stderr)
        return 130


if __name__ == "__main__":
    sys.exit(main())
