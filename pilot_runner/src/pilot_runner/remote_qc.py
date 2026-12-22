"""The eukaryote check run by a Claude cloud session instead of on this PC ([qc] remote = true).

The PC's QC step does the cheap parts that need its own files (host screen, rRNA links through
the assembly graph, contig depths) and writes a request package:

    <remote_outbox>/<job>.qcreq.tar.gz   bins/, organelle_candidates/, host_screen*.tsv,
                                          contig_depth.tsv, rrna_links.out/, extra/, job.json
    <remote_outbox>/<job>.qcreq.json     job.json again, written last: the request is complete

A cloud session runs DIAMOND, the marker scan, the rRNA scan and both euk_qc runs with the
same commands (research/cloud-qc/kit/cloud_qc.py) and returns

    <remote_inbox>/<job>.qcres.tar.gz    diamond.tsv, markers.out/, rrna.out/, euk_qc/,
                                          organelles/, cloud_qc.log, plus the PC's own files
    <remote_inbox>/<job>.qcres.json      request_id, sha256 of the tar, tool versions; last

A result too big to copy in one piece comes as <remote_inbox>/<job>.qcres.parts/ holding
<job>.qcres.tar.gz.partNN files instead of the tar, and the json lists them ("parts": name,
bytes, sha256 each). The PC checks every part, joins them into the tar, checks the tar's
sha256 as usual, and removes the parts folder when the result is taken.

The next time the QC step runs it checks the result against the current request (same id,
same sha256), unpacks it and finishes the step as if it had run here. Taken packages move
to <remote_outbox>/taken/. Delete a job's request to make the step ask again.
"""

from __future__ import annotations

import hashlib
import io
import json
import os
import shutil
import subprocess
import tarfile
import time
from pathlib import Path

from .config import Config
from .cloud_qc import lineage_fingerprint
from .stages import StageError, log

PACKAGE_VERSION = 1
# what the cloud returns; anything else in a result package is ignored
RESULT_MEMBERS = ("diamond.tsv", "markers.out", "rrna.out", "euk_qc", "organelles", "cloud_qc.log",
                  "host_screen.tsv", "host_screen.bins.tsv", "contig_depth.tsv", "rrna_links.out",
                  "reference_markers.out", "eukcc")
DEFAULT_REFERENCE_LINEAGE = "eukaryota_odb12.2"
# the PC's own files that the cloud needs and hands back unchanged
REQUEST_FILES = ("host_screen.tsv", "host_screen.bins.tsv", "contig_depth.tsv", "rrna_links.out")


class RemoteWait(Exception):
    """The QC step is waiting for a cloud result. Not a failure: the job resumes when it arrives."""


def _dirs(cfg: Config) -> tuple[Path, Path]:
    q = cfg.raw["qc"]
    return Path(q["remote_outbox"]), Path(q["remote_inbox"])


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _fingerprint(path: str) -> dict:
    """Size of a database file, or of each file in a database folder: the cloud's copy must match."""
    if not path:
        return {}
    p = Path(path)
    if p.is_dir():
        return {f.name: f.stat().st_size for f in sorted(p.iterdir()) if f.is_file()}
    if p.is_file():
        return {p.name: p.stat().st_size}
    return {}


def _lineage_paths(cmd: list[str]) -> list[str]:
    """The --lineage arguments of a euk_qc scan-markers command, as given."""
    paths, on = [], False
    for a in cmd:
        if a == "--lineage":
            on = True
            continue
        if on and a.startswith("--"):
            on = False
        if on:
            paths.append(a)
    return paths


def _lineage_names(cmd: list[str]) -> list[str]:
    """Folder names of the --lineage sets in a euk_qc scan-markers command."""
    names, on = [], False
    for a in cmd:
        if a == "--lineage":
            on = True
            continue
        if on and a.startswith("--"):
            on = False
        if on:
            names.append(Path(a.replace("\\", "/")).name)
    return names


def _reference_lineage(cmd: list[str]) -> str:
    """The marker set named in a compleasm/BUSCO commands.reference_markers (-l or --lineage); the
    cloud runs compleasm with it. Default eukaryota_odb12.2. (A euk_qc scan-markers command goes
    as reference_lineages instead, and the cloud runs that same scan.)"""
    for i, a in enumerate(cmd[:-1]):
        if a in ("-l", "--lineage"):
            return Path(str(cmd[i + 1]).replace("\\", "/")).name
    return DEFAULT_REFERENCE_LINEAGE


def check_supported(cfg: Config) -> None:
    """The commands a remote run can reproduce in the cloud; raises StageError otherwise."""
    c = cfg.raw["commands"]
    if c.get("tiara"):
        raise StageError("[qc] remote: commands.tiara is set, and the cloud kit has no Tiara; "
                         "turn one of them off")
    if c.get("markers") and "scan-markers" not in c["markers"]:
        raise StageError("[qc] remote: commands.markers must be euk_qc scan-markers")
    if c.get("rrna") and "scan-rrna" not in c["rrna"]:
        raise StageError("[qc] remote: commands.rrna must be euk_qc scan-rrna")
    if not cfg.raw["qc"]["diamond_db"]:
        raise StageError("[qc] remote: [qc] diamond_db must be set (the cloud keeps a copy of it)")


def euk_qc_code(cfg: Config) -> str:
    """Fingerprint of the euk_qc code the QC step would run here (cloud_qc.code_fingerprint);
    the cloud refuses to grade with other code. '' if it cannot be found (not checked then)."""
    from .cloud_qc import code_fingerprint, package_dir
    env = dict(os.environ)
    env.update(cfg.env_for("qc"))
    try:
        return code_fingerprint(package_dir(cfg.tool("python"), "euk_qc", env))
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        log.warning("could not find the euk_qc code to fingerprint (%s); the cloud will not check it", exc)
        return ""


def write_request(cfg: Config, job: str, qc_dir: Path, *, candidates: list[str], organelle_files: list[str],
                  hosts: list[str], has_depth: bool, has_rrna_links: bool) -> str:
    """Pack the request for one job; returns its id. Written atomically: json last."""
    check_supported(cfg)
    q, c = cfg.raw["qc"], cfg.raw["commands"]
    outbox, _ = _dirs(cfg)
    outbox.mkdir(parents=True, exist_ok=True)
    extra = {}
    for key in ("euk_qc_config", "marker_list"):
        if q[key]:
            if not Path(q[key]).is_file():
                raise StageError(f"[qc] {key} {q[key]} is not a file")
            extra[key] = Path(q[key]).name
    ref_cmd = c.get("reference_markers") or []
    refs = _lineage_names(ref_cmd) if "scan-markers" in ref_cmd else []
    spec = {
        # 2 only when the request needs it: a version-1 kit would drop the reference markers silently
        "package_version": 2 if refs else PACKAGE_VERSION,
        "job": job,
        "created": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "nonce": time.time_ns(),              # two requests for one job never share an id
        "candidates": candidates,
        "organelle_files": organelle_files,
        "hosts": hosts,
        "host_min_containment": cfg.raw["host"]["min_containment"],
        "host_min_hits": cfg.raw["host"]["min_hits"],
        "has_depth": has_depth,
        "has_rrna_links": has_rrna_links,
        "diamond_args": c["diamond"][1:],     # the cloud supplies its own DIAMOND program
        "markers_lineages": _lineage_names(c["markers"]) if c.get("markers") else [],
        "rrna": bool(c.get("rrna")),
        "markers_format": q["markers_format"],
        # this table can set the tier (haptophytes, cryptophytes), so the cloud runs the PC's own scan
        "reference_lineages": refs,
        # any other command (compleasm): the cloud runs compleasm, and skips the score if it cannot
        "reference_markers": _reference_lineage(ref_cmd) if ref_cmd and not refs else "",
        "reference_markers_format": q.get("reference_markers_format", "busco"),
        "eukcc": bool(c.get("eukcc")),        # reported beside the grade, never graded
        "euk_qc_code": euk_qc_code(cfg),
        # the cloud's copy of each marker set must score as the PC's (its kept list above all)
        "lineage_fingerprints": {Path(p.replace("\\", "/")).name: lineage_fingerprint(Path(p))
                                 for k in ("markers", "reference_markers") if c.get(k)
                                 for p in _lineage_paths([str(a) for a in c[k]])},
        "extra_args": [str(a) for a in q["extra_args"]],
        "extra_files": extra,
        "evidence": [k for k in ("taxdump", "lineages", "organelle_subjects") if q[k]],
        "circular_glob": cfg.raw["place"]["circular_glob"],
        "fingerprints": {k: _fingerprint(q[k]) for k in ("diamond_db", "taxdump", "lineages",
                                                          "organelle_subjects") if q[k]},
    }
    body = json.dumps(spec, sort_keys=True)
    spec["request_id"] = f"{job}-{hashlib.sha256(body.encode()).hexdigest()[:12]}"
    tmp = outbox / f"{job}.qcreq.tar.gz.tmp"
    with tarfile.open(tmp, "w:gz") as tar:
        tar.add(qc_dir / "bins", arcname="bins")
        if organelle_files:
            tar.add(qc_dir / "organelle_candidates", arcname="organelle_candidates")
        for name in REQUEST_FILES:
            if (qc_dir / name).exists():
                tar.add(qc_dir / name, arcname=name)
        for key, name in extra.items():
            tar.add(q[key], arcname=f"extra/{name}")
        data = json.dumps(spec, indent=1).encode()
        info = tarfile.TarInfo("job.json")
        info.size, info.mtime = len(data), int(time.time())
        tar.addfile(info, io.BytesIO(data))
    _when_free(os.replace, tmp, outbox / f"{job}.qcreq.tar.gz")
    spec["sha256"] = _sha256(outbox / f"{job}.qcreq.tar.gz")
    _write_json(outbox / f"{job}.qcreq.json", spec)
    log.info("%s: cloud QC request %s written (%.1f MB)", job, spec["request_id"],
             (outbox / f"{job}.qcreq.tar.gz").stat().st_size / 1e6)
    return spec["request_id"]


BUSY_TRIES = 10         # about 9 s in all, as atomic_write_text allows


def _when_free(fn, *args):
    """Do a move, replace or delete, trying again while Windows says the file is in use.

    A package that was just written or copied in is often held for a moment by something else
    (antivirus scanning it, the indexer, the tool that copied it). Without this, that moment
    fails the job at qc although its result is good. Bounded: after BUSY_TRIES the error stands."""
    for attempt in range(BUSY_TRIES):
        try:
            return fn(*args)
        except PermissionError:
            if attempt == BUSY_TRIES - 1:
                raise
            time.sleep(0.2 * (attempt + 1))


def _write_json(path: Path, data: dict) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(data, indent=1), encoding="utf-8")
    _when_free(os.replace, tmp, path)


def _read_json(path: Path) -> dict | None:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def request_pending(cfg: Config, job: str) -> str:
    """The id of this job's open request, or '' if there is none."""
    outbox, _ = _dirs(cfg)
    req = _read_json(outbox / f"{job}.qcreq.json")
    return req.get("request_id", "") if req else ""


def _parts_dir(inbox: Path, job: str) -> Path:
    return inbox / f"{job}.qcres.parts"


def _parts_present(inbox: Path, job: str, res: dict) -> bool:
    """True if every part the json lists is there at its listed size (cheap: no hashing)."""
    parts = res.get("parts")
    if not isinstance(parts, list) or not parts:
        return False
    pdir = _parts_dir(inbox, job)
    try:
        return all((pdir / p["name"]).is_file() and (pdir / p["name"]).stat().st_size == int(p["bytes"])
                   for p in parts)
    except (KeyError, TypeError, ValueError, OSError):
        return False


def _join_parts(inbox: Path, job: str, res: dict) -> None:
    """Check each part's sha256 and join them, in listed order, into <job>.qcres.tar.gz."""
    pdir, tar_path = _parts_dir(inbox, job), inbox / f"{job}.qcres.tar.gz"
    tmp = tar_path.with_name(tar_path.name + ".joining")
    try:
        with open(tmp, "wb") as out:
            for p in res["parts"]:
                name = p["name"]
                if Path(name).name != name:
                    raise StageError(f"cloud QC result for {job} lists a bad part name {name!r}")
                if _sha256(pdir / name) != p["sha256"]:
                    raise StageError(f"cloud QC result for {job}: part {name} does not match its "
                                     "sha256; copy it again")
                with open(pdir / name, "rb") as src:
                    shutil.copyfileobj(src, out, 1 << 20)
        _when_free(os.replace, tmp, tar_path)
    finally:
        if tmp.exists():
            _when_free(tmp.unlink)


def result_ready(cfg: Config, job: str) -> bool:
    """True if a complete result for the job's open request is in the inbox (cheap: no hashing)."""
    outbox, inbox = _dirs(cfg)
    req, res = _read_json(outbox / f"{job}.qcreq.json"), _read_json(inbox / f"{job}.qcres.json")
    return bool(req and res and res.get("request_id") == req.get("request_id")
                and ((inbox / f"{job}.qcres.tar.gz").is_file() or _parts_present(inbox, job, res)))


def take_result(cfg: Config, job: str, qc_dir: Path) -> dict | None:
    """Unpack a matching result into qc_dir and file both packages under outbox/taken.

    None if there is no result for the open request. Raises StageError for a damaged one."""
    if not result_ready(cfg, job):
        return None
    outbox, inbox = _dirs(cfg)
    req = _read_json(outbox / f"{job}.qcreq.json")
    res = _read_json(inbox / f"{job}.qcres.json")
    tar_path = inbox / f"{job}.qcres.tar.gz"
    if not tar_path.is_file():
        _join_parts(inbox, job, res)
    if res.get("sha256") != _sha256(tar_path):
        raise StageError(f"cloud QC result for {job} does not match its sha256; copy it again")
    if res.get("status", "ok") != "ok":
        _file_taken(outbox, inbox, job, req["request_id"])   # a retry sends a new request
        raise StageError(f"cloud QC failed for {job}: {res.get('error', 'no reason given')}")
    with tarfile.open(tar_path, "r:gz") as tar:
        members = []
        for m in tar.getmembers():
            top = m.name.split("/", 1)[0]
            if top not in RESULT_MEMBERS or m.name.startswith("/") or ".." in Path(m.name).parts \
                    or not (m.isfile() or m.isdir()):
                continue
            members.append(m)
        tar.extractall(qc_dir, members=members, **({"filter": "data"} if hasattr(tarfile, "data_filter") else {}))
    for need in (["euk_qc/summary.tsv"] if req["candidates"] else []) + \
                (["organelles/organelles.tsv"] if req["organelle_files"] else []):
        if not (qc_dir / need).is_file():
            raise StageError(f"cloud QC result for {job} has no {need}")
    rid = req["request_id"]
    _file_taken(outbox, inbox, job, rid)
    return {"request_id": rid, "cloud_seconds": res.get("seconds"), "cloud": res.get("machine", "")}


def _file_taken(outbox: Path, inbox: Path, job: str, rid: str) -> None:
    """Move a job's request and result packages to outbox/taken/<request id>.*"""
    taken = outbox / "taken"
    taken.mkdir(exist_ok=True)
    for src in (outbox / f"{job}.qcreq.tar.gz", outbox / f"{job}.qcreq.json",
                inbox / f"{job}.qcres.json", inbox / f"{job}.qcres.tar.gz"):
        if src.exists():
            # shutil.move looked up at call time; doing it again after a failed try is safe (a
            # copy across drives is simply made again over the first one)
            _when_free(lambda a, b: shutil.move(a, b), str(src), str(taken / f"{rid}.{src.name.split('.', 1)[1]}"))
    pdir = _parts_dir(inbox, job)
    if pdir.is_dir():          # joined and checked: the tar under taken/ is the copy kept
        _when_free(lambda d: shutil.rmtree(d), pdir)
