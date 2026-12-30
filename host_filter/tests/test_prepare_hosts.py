"""host_filter/hosts/prepare_hosts.py: manifest, download with resume, symbiont check, pilot.toml."""

import csv
import gzip
import hashlib
import http.server
import shutil
import sys
import threading
from pathlib import Path

import pytest
from conftest import rand_seq, write_fasta

ROOT = Path(__file__).resolve().parents[2]
HOSTS_DIR = ROOT / "host_filter" / "hosts"
sys.path.insert(0, str(HOSTS_DIR))
import prepare_hosts as ph  # noqa: E402

from host_filter.screen import screen  # noqa: E402
from host_filter.sketch import Sketch  # noqa: E402

SHORTLIST = ROOT / "research" / "pilot-shortlist" / "algae_pilot_shortlist.csv"
HOST_SHORTLIST = ROOT / "research" / "host-shortlist" / "algae_host_shortlist.csv"
EXAMPLE_TOML = ROOT / "pilot_runner" / "pilot.example.toml"
PILOT_SRC = ROOT / "pilot_runner" / "src"


# ------------------------------------------------------------ manifest

def test_manifest_is_consistent():
    hosts = ph.load_hosts()
    jobs = ph.load_jobs(hosts)
    assert [n for n, h in hosts.items() if h["default"]] == ["human"]
    for n, h in hosts.items():
        assert h["accession"][:4] in ("GCA_", "GCF_") and h["assembly_dir"].startswith(h["accession"] + "_")
        assert len(h["md5"]) == 32 and h["file_bytes"] > 1_000_000
    names = ph.needed(hosts, jobs)
    assert names[0] == "human" and set(names) == {n for n, h in hosts.items() if h["role"] == "host"}


def test_every_pilot_run_has_a_decision():
    if not SHORTLIST.exists():
        pytest.skip("shortlist not in this checkout")
    jobs = ph.load_jobs(ph.load_hosts())
    assert ph.coverage(jobs, [SHORTLIST]) == []
    with open(SHORTLIST, newline="", encoding="utf-8-sig") as fh:
        accs = {r["acc"] for r in csv.DictReader(fh)}
    pilot = {j for j, row in _job_rows().items() if row["source"] == "pilot"}
    assert pilot == accs


def test_every_second_wave_run_has_a_decision():
    if not HOST_SHORTLIST.exists():
        pytest.skip("second-wave shortlist not in this checkout")
    jobs = ph.load_jobs(ph.load_hosts())
    assert ph.coverage(jobs, [HOST_SHORTLIST]) == []
    with open(HOST_SHORTLIST, newline="", encoding="utf-8-sig") as fh:
        accs = {r["acc"] for r in csv.DictReader(fh)}
    wave2 = {j for j, row in _job_rows().items() if row["source"] == "host_wave2"}
    assert wave2 == accs


def _job_rows():
    with open(HOSTS_DIR / "job_hosts.csv", newline="") as fh:
        return {r["job"]: r for r in csv.DictReader(fh)}


def test_bad_manifest_rows_refused(tmp_path):
    src = (HOSTS_DIR / "hosts.csv").read_text()
    bad = tmp_path / "hosts.csv"
    bad.write_text(src.replace("acropora_millepora,host", "Acropora Millepora,host"))
    with pytest.raises(ph.PrepError, match="lower case"):
        ph.load_hosts(bad)
    jobs = tmp_path / "jobs.csv"
    jobs.write_text("job,source,organism,habitat,hosts,basis\nSRR1,pilot,x,y,chlorella_variabilis,z\n")
    with pytest.raises(ph.PrepError, match="not a host"):
        ph.load_jobs(ph.load_hosts(), jobs)


def test_manifests_saved_with_bom_load(tmp_path):
    """HF-5: Excel saves CSV with a BOM; the first column name must still be found."""
    hosts_bom = tmp_path / "hosts.csv"
    hosts_bom.write_text((HOSTS_DIR / "hosts.csv").read_text(encoding="utf-8"), encoding="utf-8-sig")
    jobs_bom = tmp_path / "job_hosts.csv"
    jobs_bom.write_text((HOSTS_DIR / "job_hosts.csv").read_text(encoding="utf-8"), encoding="utf-8-sig")
    hosts = ph.load_hosts(hosts_bom)
    assert hosts == ph.load_hosts()
    assert ph.load_jobs(hosts, jobs_bom) == ph.load_jobs(hosts)


def test_exclude_list_with_bom_reads_like_without(tmp_path):
    """HF-2: a hand-edited exclude list with a BOM gives the same ids and header."""
    plain, bom = tmp_path / "a.txt", tmp_path / "b.txt"
    text = "# header\nctg1\tx\nctg2\n"
    plain.write_text(text, encoding="utf-8")
    bom.write_text(text, encoding="utf-8-sig")
    h = {"md5": "0"}
    assert ph._sketch_inputs(h, bom) == ph._sketch_inputs(h, plain)
    assert ph._first_line(bom) == ph._first_line(plain) == "# header"


def test_ftp_url():
    h = ph.load_hosts()["human"]
    assert ph.ftp_url(h) == ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/"
                             "GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz")


# ------------------------------------------------------------ a small NCBI stand-in

class Handler(http.server.BaseHTTPRequestHandler):
    root: Path = None
    honour_range = True
    drop_after = None          # bytes to send before cutting the first full-file response
    requests = []

    def log_message(self, *a):
        pass

    def do_GET(self):
        Handler.requests.append((self.path, self.headers.get("Range")))
        p = self.root / self.path.split("/genomes/all/", 1)[-1]
        if not p.is_file():
            self.send_error(404)
            return
        data = p.read_bytes()
        start = 0
        rng = self.headers.get("Range")
        if rng and Handler.honour_range:
            start = int(rng.split("=")[1].split("-")[0])
            if start >= len(data):
                self.send_error(416)
                return
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {start}-{len(data) - 1}/{len(data)}")
        else:
            self.send_response(200)
        body = data[start:]
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        if Handler.drop_after is not None and len(body) > Handler.drop_after:
            self.wfile.write(body[:Handler.drop_after])
            Handler.drop_after = None
            self.close_connection = True
            return
        self.wfile.write(body)


@pytest.fixture
def ncbi(tmp_path, monkeypatch):
    root = tmp_path / "ncbi"
    root.mkdir()
    Handler.root, Handler.honour_range, Handler.drop_after, Handler.requests = root, True, None, []
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    monkeypatch.setattr(ph, "FTP", f"http://127.0.0.1:{srv.server_address[1]}/genomes/all")
    yield root
    srv.shutdown()


def publish(root: Path, name: str, acc: str, records, role="host", checks=(), default=False):
    """Put a genome on the stand-in server; return its hosts.csv row."""
    d = f"{acc}_{name}"
    digits = acc[4:13]
    folder = root / acc[:3] / digits[0:3] / digits[3:6] / digits[6:9] / d
    folder.mkdir(parents=True)
    raw = "".join(f">{h}\n{s}\n" for h, s in records).encode()
    gz = folder / f"{d}_genomic.fna.gz"
    gz.write_bytes(gzip.compress(raw))
    md5 = hashlib.md5(gz.read_bytes()).hexdigest()
    (folder / "md5checksums.txt").write_text(f"{md5}  ./{gz.name}\n")
    return {"name": name, "role": role, "default": default, "species": name, "accession": acc,
            "assembly_dir": d, "file_bytes": gz.stat().st_size, "md5": md5, "genome_mb": "0.1",
            "checks": list(checks), "notes": ""}


# ------------------------------------------------------------ download

def test_download_resumes_after_a_dropped_connection(ncbi, tmp_path, monkeypatch):
    h = publish(ncbi, "coral", "GCA_000000011.1", [("c1", rand_seq(200_000, 1))])
    Handler.drop_after = 10_000
    db = tmp_path / "db"
    real_fetch = ph.fetch
    monkeypatch.setattr(ph, "fetch", lambda url, dest, size=0, **kw:
                        real_fetch(url, dest, size, sleep=lambda s: None, log=lambda *a: None))
    got = ph.download(db, h, log=lambda *a: None)
    assert hashlib.md5(got.read_bytes()).hexdigest() == h["md5"]
    ranges = [r for _, r in Handler.requests if r]
    assert ranges and ranges[0] == "bytes=10000-"
    # done once: no more requests
    n = len(Handler.requests)
    ph.download(db, h, log=lambda *a: None)
    assert len(Handler.requests) == n


def test_download_restarts_when_server_ignores_range(ncbi, tmp_path):
    h = publish(ncbi, "coral", "GCA_000000012.1", [("c1", rand_seq(200_000, 2))])
    Handler.drop_after, Handler.honour_range = 5_000, False
    dest = tmp_path / "g.fna.gz"
    ph.fetch(ph.ftp_url(h), dest, h["file_bytes"], sleep=lambda s: None, log=lambda *a: None)
    assert hashlib.md5(dest.read_bytes()).hexdigest() == h["md5"]


def test_wrong_md5_is_downloaded_again_then_refused(ncbi, tmp_path):
    h = publish(ncbi, "coral", "GCA_000000013.1", [("c1", rand_seq(50_000, 3))])
    db = tmp_path / "db"
    g = ph.genome_path(db, h)
    g.parent.mkdir(parents=True)
    g.write_bytes(b"corrupt")
    assert ph.download(db, h, log=lambda *a: None) == g          # replaced by a good copy
    bad = dict(h, md5="0" * 32)
    (g.with_name(g.name + ".md5ok")).unlink()
    # live md5checksums.txt matches the file: accepted with a note (NCBI updated the file)
    notes = []
    ph.download(db, bad, log=notes.append)
    assert any("updated" in n for n in notes)


def test_missing_assembly_is_a_clear_error(ncbi, tmp_path):
    h = publish(ncbi, "coral", "GCA_000000014.1", [("c1", rand_seq(10_000, 4))])
    h = dict(h, assembly_dir="GCA_000000014.1_gone")
    with pytest.raises(ph.PrepError, match="HTTP 404"):
        ph.download(tmp_path / "db", h, log=lambda *a: None)


# ------------------------------------------------------------ symbiont check and sketch

def test_symbiont_contigs_are_left_out_of_the_host_sketch(ncbi, tmp_path):
    coral = rand_seq(400_000, 21)
    alga = rand_seq(150_000, 22)
    hosts = {
        "alga": publish(ncbi, "alga", "GCA_000000021.1", [("a1", alga)], role="check"),
        "coral": publish(ncbi, "coral", "GCA_000000022.1",
                         [("chr1", coral[:200_000]), ("chr2", coral[200_000:]),
                          ("contam_1 symbiont piece", alga[20_000:60_000])], checks=["alga"]),
    }
    db = tmp_path / "Algae Data" / "db host"          # spaces, as on the PC
    log = []
    hsk = ph.build_host(db, hosts["coral"], hosts, threads=2, skip_checks=False, log=log.append)
    excl = (db / "coral.exclude.txt").read_text().splitlines()
    assert [l.split("\t")[0] for l in excl if not l.startswith("#")] == ["contam_1"]
    sk = Sketch.read(hsk)
    assert sk.meta["excluded_sequences"] == 1

    q = tmp_path / "q.fa"
    write_fasta(q, [("alg", alga[25_000:55_000]), ("cor", coral[10_000:40_000])])
    calls = {r.contig: r.call for r in screen([q], [sk])}
    assert calls == {"alg": "clean", "cor": "host"}

    # second run: nothing rebuilt
    log.clear()
    ph.build_host(db, hosts["coral"], hosts, threads=2, skip_checks=False, log=log.append)
    assert not any("host_filter" in l for l in log)


# ------------------------------------------------------------ pilot.toml

try:
    import tomllib
except ImportError:             # Python 3.10: the pilot.toml step needs 3.11
    tomllib = None
needs_tomllib = pytest.mark.skipif(tomllib is None, reason="needs Python 3.11 (tomllib)")


def _fake_sketches(db: Path, names):
    db.mkdir(parents=True, exist_ok=True)
    for n in names:
        (db / f"{n}.hsk").write_bytes(b"x")


@needs_tomllib
def test_config_fills_host_tables_and_passes_pilot_runner(tmp_path):
    hosts = ph.load_hosts()
    jobs = ph.load_jobs(hosts)
    db = tmp_path / "Algae Data" / "db host"
    _fake_sketches(db, ["human", "acropora_millepora", "paramecium_bursaria_186b"])
    cfg = tmp_path / "pilot.toml"
    shutil.copy(EXAMPLE_TOML, cfg)
    ph.write_config(cfg, db, hosts, jobs, log=lambda *a: None)
    data = tomllib.loads(cfg.read_text())
    h = data["host"]
    assert h["default"] == ["human"]
    assert h["sketches"]["human"] == str(db / "human.hsk")
    assert h["by_job"]["SRR10571397"] == ["acropora_millepora"]
    assert h["by_job"]["DRR345594"] == ["paramecium_bursaria_186b"]      # dd1 not sketched yet
    assert "SRR10386858" not in h["by_job"]                              # cassiopea not sketched
    assert h["min_containment"] == 0.3 and h["min_hits"] == 3
    # the rest of the file is untouched
    assert data["place"] == tomllib.loads(EXAMPLE_TOML.read_text())["place"]
    assert len(data["coassembly"]) == 3
    assert len(list(tmp_path.glob("pilot.toml.*.bak"))) == 1

    if str(PILOT_SRC) not in sys.path:
        sys.path.insert(0, str(PILOT_SRC))
    from pilot_runner.config import load_config
    from pilot_runner.jobs import host_names, Job, Run
    c = load_config(cfg)
    job = Job("SRR10571397", [Run("SRR10571397", habitat="symbiont_host")])
    assert host_names(c, job) == ["human", "acropora_millepora"]

    # idempotent: same sketches, same file, no new backup
    before = cfg.read_text()
    ph.write_config(cfg, db, hosts, jobs, log=lambda *a: None)
    assert cfg.read_text() == before
    assert len(list(tmp_path.glob("pilot.toml.*.bak"))) == 1


@needs_tomllib
def test_config_keeps_user_entries_and_settings(tmp_path):
    hosts = ph.load_hosts()
    jobs = ph.load_jobs(hosts)
    db = tmp_path / "db"
    _fake_sketches(db, ["human"])
    cfg = tmp_path / "pilot.toml"
    lines = ["[run]", "threads = 8", "",
             "[host]", "default = ['mine']", "min_containment = 0.4", "",
             "[host.sketches]", 'mine = "E:\\\\it\'s\\\\mine.hsk"', "",
             "[host.by_job]", "SRR999 = ['mine']", "",
             "[[coassembly]]", "name = 'x'", "runs = ['SRR1']", ""]
    cfg.write_bytes("\r\n".join(lines).encode())          # Windows line endings
    ph.write_config(cfg, db, hosts, jobs, log=lambda *a: None)
    h = tomllib.loads(cfg.read_text())
    assert h["run"]["threads"] == 8 and h["coassembly"][0]["name"] == "x"
    h = h["host"]
    assert h["default"] == ["mine", "human"]
    assert h["sketches"]["mine"] == "E:\\it's\\mine.hsk"
    assert h["by_job"]["SRR999"] == ["mine"]
    assert h["min_containment"] == 0.4 and h["min_hits"] == 3
    raw = cfg.read_bytes()
    assert b"\r\n" in raw and b"\n" not in raw.replace(b"\r\n", b"")     # still CRLF throughout


@needs_tomllib
def test_config_keeps_user_hosts_on_listed_jobs(tmp_path):
    hosts = ph.load_hosts()
    jobs = ph.load_jobs(hosts)
    db = tmp_path / "db"
    _fake_sketches(db, ["human", "acropora_millepora"])
    mine = tmp_path / "mine.hsk"
    mine.write_bytes(b"x")
    cfg = tmp_path / "pilot.toml"
    cfg.write_text(f"[host.sketches]\nmine = '{mine}'\n\n[host.by_job]\n"
                   "SRR10571397 = ['mine']\nSRR29605924 = ['mine']\n")
    ph.write_config(cfg, db, hosts, jobs, log=lambda *a: None)
    bj = tomllib.loads(cfg.read_text())["host"]["by_job"]
    assert bj["SRR10571397"] == ["acropora_millepora", "mine"]
    assert bj["SRR29605924"] == ["mine"]


@needs_tomllib
def test_config_appends_when_there_is_no_host_table(tmp_path):
    db = tmp_path / "db"
    _fake_sketches(db, ["human"])
    cfg = tmp_path / "pilot.toml"
    cfg.write_text("[run]\nthreads = 8")
    ph.write_config(cfg, db, ph.load_hosts(), ph.load_jobs(ph.load_hosts()), log=lambda *a: None)
    data = tomllib.loads(cfg.read_text())
    assert data["run"]["threads"] == 8 and data["host"]["default"] == ["human"]


def test_plan_runs_offline(tmp_path, capsys):
    extra = ["--shortlist", str(SHORTLIST)] if SHORTLIST.exists() else []
    assert ph.main(["plan", "--db", str(tmp_path)] + extra) == 0
    out = capsys.readouterr().out
    assert "GCF_009914755.1" in out and "GB still to download" in out


# ------------------------------------------------------------ review follow-ups

def test_file_changed_size_at_ncbi_is_still_fetched(ncbi, tmp_path):
    """hosts.csv says one size, NCBI now serves a smaller file that matches its live MD5."""
    h = publish(ncbi, "coral", "GCA_000000031.1", [("c1", rand_seq(80_000, 31))])
    stale = dict(h, file_bytes=h["file_bytes"] + 5_000, md5="1" * 32)
    notes = []
    got = ph.download(tmp_path / "db", stale, log=notes.append)
    assert hashlib.md5(got.read_bytes()).hexdigest() == h["md5"]
    assert any("updated" in n for n in notes)


def test_part_file_longer_than_the_server_file_starts_again(ncbi, tmp_path):
    h = publish(ncbi, "coral", "GCA_000000032.1", [("c1", rand_seq(30_000, 32))])
    dest = tmp_path / "g.fna.gz"
    (tmp_path / "g.fna.gz.part").write_bytes(b"x" * (h["file_bytes"] + 100))
    ph.fetch(ph.ftp_url(h), dest, 0, sleep=lambda s: None, log=lambda *a: None)
    assert hashlib.md5(dest.read_bytes()).hexdigest() == h["md5"]


def test_complete_part_file_is_taken_on_416(ncbi, tmp_path):
    h = publish(ncbi, "coral", "GCA_000000033.1", [("c1", rand_seq(30_000, 33))])
    dest = tmp_path / "g.fna.gz"
    src = next(ncbi.rglob("*_genomic.fna.gz"))
    (tmp_path / "g.fna.gz.part").write_bytes(src.read_bytes())
    ph.fetch(ph.ftp_url(h), dest, 0, sleep=lambda s: None, log=lambda *a: None)
    assert hashlib.md5(dest.read_bytes()).hexdigest() == h["md5"]


def test_retry_budget_resets_after_progress(ncbi, tmp_path, monkeypatch):
    """Ten drops in a row, each after some data, must not exhaust 3 retries."""
    h = publish(ncbi, "coral", "GCA_000000034.1", [("c1", rand_seq(400_000, 34))])
    drops = {"left": 10}
    orig = Handler.do_GET

    def flaky(self):
        if drops["left"]:
            drops["left"] -= 1
            Handler.drop_after = 3_000
        orig(self)
    monkeypatch.setattr(Handler, "do_GET", flaky)
    dest = tmp_path / "g.fna.gz"
    ph.fetch(ph.ftp_url(h), dest, h["file_bytes"], retries=3, sleep=lambda s: None, log=lambda *a: None)
    assert hashlib.md5(dest.read_bytes()).hexdigest() == h["md5"]


def test_changed_thresholds_rerun_the_symbiont_check(ncbi, tmp_path):
    coral, alga = rand_seq(200_000, 41), rand_seq(80_000, 42)
    hosts = {
        "alga": publish(ncbi, "alga", "GCA_000000041.1", [("a1", alga)], role="check"),
        "coral": publish(ncbi, "coral", "GCA_000000042.1",
                         [("chr1", coral), ("contam", alga[:40_000])], checks=["alga"]),
    }
    db = tmp_path / "db"
    ph.build_host(db, hosts["coral"], hosts, 1, False, log=lambda *a: None)
    log = []
    ph.build_host(db, hosts["coral"], hosts, 1, False, log=log.append)
    assert not any("screening" in l for l in log)
    ph.build_host(db, hosts["coral"], hosts, 1, False, min_containment=0.5, log=log.append)
    assert any("screening" in l for l in log)
    assert "min_containment=0.5" in (db / "coral.exclude.txt").read_text()
    # same exclude list as before, so the host sketch is not rebuilt
    assert not any("sketching coral" in l for l in log)


@needs_tomllib
def test_config_never_leaves_a_dangling_host(tmp_path):
    hosts = ph.load_hosts()
    jobs = ph.load_jobs(hosts)
    db = tmp_path / "db"
    _fake_sketches(db, [])                                  # nothing sketched in this --db
    mine = tmp_path / "my human.hsk"
    mine.write_bytes(b"x")
    cfg = tmp_path / "pilot.toml"
    text = EXAMPLE_TOML.read_text()
    text = text.replace("default = []", "default = [\"human\"]")
    text = text.replace("# human = 'D:\\Algae_Data\\db\\host\\human.hsk'              # ADJUST",
                        f"human = '{mine}'\nacropora_millepora = '{tmp_path / 'gone.hsk'}'")
    text = text.replace("# SRR12345678 = [\"acropora\"]", "co_mine = [\"acropora_millepora\", \"human\"]")
    cfg.write_text(text)
    assert tomllib.loads(text)["host"]["by_job"] == {"co_mine": ["acropora_millepora", "human"]}
    logs = []
    ph.write_config(cfg, db, hosts, jobs, log=logs.append)
    h = tomllib.loads(cfg.read_text())["host"]
    assert h["sketches"]["human"] == str(mine) and h["default"] == ["human"]   # the user's own kept
    assert h["by_job"]["co_mine"] == ["acropora_millepora", "human"]           # path kept, so is the row
    if str(PILOT_SRC) not in sys.path:
        sys.path.insert(0, str(PILOT_SRC))
    from pilot_runner.config import load_config
    load_config(cfg)
    assert any("does not exist" in l for l in logs)


def test_comments_above_the_next_table_are_kept():
    text = ("[run]\nthreads = 8\n\n[host]\ndefault = []\n# old host note\n\n"
            "[host.by_job]\n# example row\n\n# notes about placement\n[place]\ntree = 'x'\n")
    new = ph.replace_host_tables(text, "[host]\ndefault = []\n")
    assert "# notes about placement\n[place]" in new
    assert "old host note" not in new and "example row" not in new


def test_crlf_files_stay_crlf():
    text = "[run]\r\nthreads = 8\r\n\r\n[host]\r\ndefault = []\r\n\r\n[place]\r\ntree = 'x'\r\n"
    new = ph.replace_host_tables(text, "[host]\ndefault = [\"human\"]\n")
    assert "\n" not in new.replace("\r\n", "")


def test_host_sketch_leaves_out_kmers_shared_with_its_algae(ncbi, tmp_path):
    shared, plant, alga = rand_seq(2_000, 51), rand_seq(200_000, 52), rand_seq(80_000, 53)
    hosts = {
        "alga": publish(ncbi, "alga", "GCA_000000051.1", [("a1", alga + shared)], role="check"),
        "plant": publish(ncbi, "plant", "GCA_000000052.1", [("chr1", plant + shared)], checks=["alga"]),
    }
    hsk = ph.build_host(tmp_path / "db", hosts["plant"], hosts, 1, False, log=lambda *a: None)
    q = write_fasta(tmp_path / "q.fa", [("rrna", shared), ("plant", plant[:5_000])])
    assert {r.contig: r.call for r in screen([q], [Sketch.read(hsk)])} == {"rrna": "clean", "plant": "host"}
