"""Research register: an append-only evidence log per bin, plus the current verdict.

Files under one register folder (default D:\\Algae_Data\\register):
  evidence.tsv  - one row per piece of evidence, never edited or deleted
  verdicts.tsv  - current verdict per (job, bin); rebuilt from evidence.tsv
  raw/<source>/ - frozen raw results (e.g. MGDB hits) referenced by raw_path

Standard library only. Stdlib csv with tab delimiter; UTF-8.
"""
from __future__ import annotations

import csv
import datetime as _dt
import hashlib
import json
import os
import re
import shutil
import time
from contextlib import contextmanager
from pathlib import Path

EVIDENCE_FIELDS = [
    "entry_id", "recorded_utc", "job", "bin", "source", "method", "query_id",
    "target", "result", "value", "verdict_after", "reason", "raw_path", "recorded_by",
    # added 2026-12-18 (review round 2): identity is only meaningful with its alignment context
    "seq_type",          # aa | nt
    "aln_len",           # aligned length (residues or bp)
    "qcov",              # % of the query covered
    "scov",              # % of the subject covered
    "independence_key",  # rows sharing a key are one observation (e.g. same plastid, same source sample)
]
METRIC_FIELDS = ("seq_type", "aln_len", "qcov", "scov", "independence_key")
VERDICT_FIELDS = ["job", "bin", "verdict", "since_utc", "entry_id", "reason", "n_entries"]

VERDICTS = (
    "known_species",               # species named, genome or marker at species level
    "known_species_no_genome",     # named species, but no published genome to compare
    "previously_observed_unnamed",  # seen before in public data, no formal name
    "candidate_new_species",
    "candidate_new_genus_or_deeper",
    "contamination_or_host",
    "artefact",                    # not a new organism: e.g. a known species' mitochondrion miscalled
    "not_algal",
    "unresolved",
)
SOURCES = (
    "pipeline", "genome_ani", "18S", "plastid_marker", "organelle_ani", "mgdb",
    "biosample", "literature", "batch_review", "manual",
)

# Which source may replace the current verdict: a later row replaces it only if its source has equal or higher
# precedence (equal: the latest wins). Evidence rows without a verdict never change a verdict.
# biosample ranks with mgdb: it is metadata, not a judgement.
SOURCE_PRECEDENCE = {
    "manual": 5, "literature": 4, "batch_review": 3,
    "organelle_ani": 2, "genome_ani": 2, "18S": 2, "plastid_marker": 2,
    "mgdb": 1, "biosample": 1, "pipeline": 0,
}

# pipeline call -> register verdict (first assessment only; later evidence can overrule)
PIPELINE_MAP = {
    "known_species": "known_species",
    "host": "contamination_or_host",
    "not_algal": "not_algal",
    "new_species_candidate": "candidate_new_species",
    "new_genus_candidate": "candidate_new_genus_or_deeper",
    "new_family_candidate": "candidate_new_genus_or_deeper",
    "new_class_or_deeper": "candidate_new_genus_or_deeper",
}

_ID_RE = re.compile(r"^[A-Za-z0-9_.:#|\-]+$")


def now_utc() -> str:
    return _dt.datetime.now(_dt.timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def _clean(v) -> str:
    """Tabs and newlines would break the TSV: fold them to spaces."""
    return re.sub(r"[\t\r\n]+", " ", "" if v is None else str(v)).strip()


class Register:
    def __init__(self, root: str | os.PathLike):
        self.root = Path(root)
        self.evidence_path = self.root / "evidence.tsv"
        self.verdicts_path = self.root / "verdicts.tsv"
        self.lock_path = self.root / "register.lock"
        self.lock_timeout = 30.0  # seconds to wait for another writer

    @contextmanager
    def _lock(self):
        """Exclusive lock file around append + rebuild: created with O_EXCL, retried until the timeout."""
        self.root.mkdir(parents=True, exist_ok=True)
        deadline = time.monotonic() + self.lock_timeout
        while True:
            try:
                fd = os.open(self.lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                break
            except FileExistsError:
                if time.monotonic() >= deadline:
                    raise TimeoutError(f"register is locked ({self.lock_path}); remove the file if no writer is running")
                time.sleep(0.05)
        try:
            os.write(fd, f"pid {os.getpid()} {now_utc()}\n".encode())
            os.close(fd)
            yield
        finally:
            try:
                os.unlink(self.lock_path)
            except FileNotFoundError:
                pass

    # ---- reading
    def entries(self) -> list[dict]:
        if not self.evidence_path.exists():
            return []
        with open(self.evidence_path, encoding="utf-8", newline="") as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def history(self, job: str, bin_: str) -> list[dict]:
        return [e for e in self.entries() if e["job"] == job and e["bin"] == bin_]

    def seen(self, query_id: str, method: str | None = None) -> list[dict]:
        """Earlier evidence with this query id (e.g. an MGDB protein hash): avoids repeat searches."""
        return [e for e in self.entries()
                if e["query_id"] == query_id and (method is None or e["method"] == method)]

    # ---- writing
    def _init(self):
        self.root.mkdir(parents=True, exist_ok=True)
        if not self.evidence_path.exists():
            with open(self.evidence_path, "w", encoding="utf-8", newline="") as f:
                csv.writer(f, delimiter="\t").writerow(EVIDENCE_FIELDS)
            return
        with open(self.evidence_path, encoding="utf-8", newline="") as f:
            header = next(csv.reader(f, delimiter="\t"), [])
        if header != EVIDENCE_FIELDS:
            self._migrate(header)

    def _migrate(self, header):
        """Add new columns (empty for old rows). Rows are not changed otherwise.
        The old file is copied to a timestamped backup, the new file is written to a temp file and swapped in
        with os.replace, so a crash at any point leaves the original evidence.tsv in place."""
        old = set(header) - set(EVIDENCE_FIELDS)
        if old:
            raise ValueError(f"evidence.tsv has unknown columns {sorted(old)}")
        rows = self.entries()
        stamp = now_utc().replace("-", "").replace(":", "")
        bak = self.evidence_path.with_name(f"evidence.tsv.bak-{stamp}-{len(rows)}rows")
        n = 1
        while bak.exists():
            bak = self.evidence_path.with_name(f"evidence.tsv.bak-{stamp}-{len(rows)}rows-{n}")
            n += 1
        shutil.copy2(self.evidence_path, bak)
        tmp = self.evidence_path.with_suffix(".tsv.tmp")
        with open(tmp, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, EVIDENCE_FIELDS, delimiter="\t", restval="")
            w.writeheader()
            w.writerows(rows)
        os.replace(tmp, self.evidence_path)

    def add(self, *, job, bin, source, method="", query_id="", target="", result="",
            value="", verdict_after="", reason="", raw_path="", recorded_by="",
            recorded_utc=None, seq_type="", aln_len="", qcov="", scov="",
            independence_key="") -> dict:
        if source not in SOURCES:
            raise ValueError(f"source must be one of {SOURCES}, got {source!r}")
        if verdict_after and verdict_after not in VERDICTS:
            raise ValueError(f"verdict must be one of {VERDICTS}, got {verdict_after!r}")
        if seq_type not in ("", "aa", "nt"):
            raise ValueError("seq_type must be aa or nt")
        if value and source in ("mgdb", "plastid_marker", "18S", "organelle_ani") and not seq_type:
            raise ValueError("an identity value needs seq_type (aa or nt)")
        if verdict_after and not _clean(reason):
            raise ValueError("a verdict needs a reason")
        for k, v in (("job", job), ("bin", bin)):
            if not v or not _ID_RE.match(v):
                raise ValueError(f"bad {k}: {v!r}")
        with self._lock():
            return self._add_locked(job, bin, source, method, query_id, target, result, value, verdict_after,
                                    reason, raw_path, recorded_by, recorded_utc, seq_type, aln_len, qcov, scov,
                                    independence_key)

    def _next_entry_id(self) -> str:
        """One above the highest existing id (a row count would repeat an id after a gap)."""
        top = 0
        for e in self.entries():
            m = re.fullmatch(r"E(\d+)", e.get("entry_id", ""))
            if m:
                top = max(top, int(m.group(1)))
        return f"E{top + 1:06d}"

    def _add_locked(self, job, bin, source, method, query_id, target, result, value, verdict_after,
                    reason, raw_path, recorded_by, recorded_utc, seq_type, aln_len, qcov, scov,
                    independence_key) -> dict:
        self._init()
        row = {
            "recorded_utc": recorded_utc or now_utc(), "job": job, "bin": bin, "source": source,
            "method": method, "query_id": query_id, "target": target, "result": result,
            "value": value, "verdict_after": verdict_after, "reason": reason,
            "raw_path": raw_path, "recorded_by": recorded_by, "seq_type": seq_type,
            "aln_len": aln_len, "qcov": qcov, "scov": scov, "independence_key": independence_key,
        }
        row = {k: _clean(v) for k, v in row.items()}
        row["entry_id"] = self._next_entry_id()
        # a write cut short, or a hand edit, can leave the last line without its line end: the new
        # row would then be glued to it and both lost
        with open(self.evidence_path, "rb") as f:
            f.seek(-1, os.SEEK_END)
            glue = f.read(1) != b"\n"
        with open(self.evidence_path, "a", encoding="utf-8", newline="") as f:
            if glue:
                f.write("\r\n")
            csv.DictWriter(f, EVIDENCE_FIELDS, delimiter="\t", restval="").writerow(row)
            f.flush()
            os.fsync(f.fileno())
        self._rebuild_locked()
        return row

    def freeze_raw(self, source: str, job: str, bin_: str, payload, label: str = "") -> str:
        """Save a raw result (dict/list or text) under raw/<source>/ and return its path
        relative to the register root. The name carries a short sha256 so a file is never
        overwritten by a different result."""
        text = payload if isinstance(payload, str) else json.dumps(payload, indent=1, sort_keys=True)
        h = hashlib.sha256(text.encode("utf-8")).hexdigest()[:12]
        day = now_utc()[:10]
        safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", label)[:40]
        # job and bin come here before add() has checked them; ':' and '/' must not reach a file name
        who = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{job}_{bin_}")
        name = f"{day}_{who}{'_' + safe if safe else ''}_{h}.json"
        d = self.root / "raw" / source
        d.mkdir(parents=True, exist_ok=True)
        p = d / name
        if not p.exists():
            tmp = p.with_name(p.name + ".tmp")      # a cut-off write must not stay as the frozen result
            tmp.write_text(text, encoding="utf-8")
            os.replace(tmp, p)
        return str(p.relative_to(self.root)).replace("\\", "/")

    def rebuild_verdicts(self) -> list[dict]:
        """Rebuild verdicts.tsv from the evidence. Under the lock: otherwise a reader that started
        before another writer's add could put its older table over the newer one."""
        with self._lock():
            return self._rebuild_locked()

    def _rebuild_locked(self) -> list[dict]:
        cur: dict[tuple, dict] = {}
        counts: dict[tuple, int] = {}
        for e in self.entries():
            k = (e["job"], e["bin"])
            counts[k] = counts.get(k, 0) + 1
            if e["verdict_after"] and (k not in cur or SOURCE_PRECEDENCE.get(e["source"], 0) >= cur[k]["_rank"]):
                cur[k] = {"_rank": SOURCE_PRECEDENCE.get(e["source"], 0), "job": k[0], "bin": k[1], "verdict": e["verdict_after"],
                          "since_utc": e["recorded_utc"], "entry_id": e["entry_id"],
                          "reason": e["reason"]}
        rows = []
        for k in sorted(counts):
            r = cur.get(k, {"job": k[0], "bin": k[1], "verdict": "unresolved", "since_utc": "",
                            "entry_id": "", "reason": "no verdict recorded"})
            r.pop("_rank", None)
            r["n_entries"] = counts[k]
            rows.append(r)
        tmp = self.verdicts_path.with_suffix(".tsv.tmp")
        with open(tmp, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, VERDICT_FIELDS, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        os.replace(tmp, self.verdicts_path)
        return rows


def _pipeline_call(row: dict) -> str:
    call = row.get("call", "")
    return call.split(":", 1)[1] if call.startswith("organelle:") else call


def seed_from_pilot(reg: Register, bins_tsv: str | os.PathLike, run_label: str,
                    recorded_by: str = "seed") -> int:
    """Record the pipeline's first assessment for every bin that got a call worth tracking:
    HQ/MQ bins, and any bin (nuclear or organelle) with a novelty or genome-ANI call.
    Idempotent per run_label: a bin already seeded from that run is skipped."""
    entries = reg.entries()
    done = {(e["job"], e["bin"]) for e in entries
            if e["source"] == "pipeline" and e["method"] == f"pilot:{run_label}"}
    # bins whose verdict was set by later review: a re-run records evidence, not a verdict
    reviewed = {(e["job"], e["bin"]) for e in entries
                if e["source"] != "pipeline" and e["verdict_after"]}
    n = 0
    with open(bins_tsv, encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            call = _pipeline_call(r)
            if not (r.get("tier") in ("HQ", "MQ") or r.get("novelty") or r.get("ani_call")):
                continue
            if (r["job"], r["bin"]) in done:
                continue
            verdict = PIPELINE_MAP.get(call)
            if verdict is None and call != "rejected":     # a rejected bin's novelty is not a candidate
                verdict = PIPELINE_MAP.get(r.get("novelty", ""))
            unmapped = verdict is None  # e.g. call "unplaced": no register mapping, so it is recorded as unresolved
            verdict = verdict or "unresolved"
            if r.get("ani_call") == "no_close_genome" and verdict == "known_species":
                verdict = "known_species_no_genome"
            bits = [f"kind={r.get('kind','')}", f"tier={r.get('tier','') or '-'}", f"call={r.get('call','')}"]
            for c in ("novelty_basis", "nuclear_taxon", "nuclear_identity", "plastid_taxon",
                      "plastid_identity", "ani", "ani_af", "ani_organism"):
                if r.get(c):
                    bits.append(f"{c}={r[c]}")
            reason = "pipeline first assessment"
            if unmapped:
                reason += f"; pipeline call {call!r} has no verdict mapping, recorded as unresolved"
            if r.get("needs_review"):
                reason += "; needs_review: " + r["needs_review"]
            if (r["job"], r["bin"]) in reviewed:
                reason = f"pipeline call would be {verdict}; verdict kept from review. " + reason
                verdict = ""
            reg.add(job=r["job"], bin=r["bin"], source="pipeline", method=f"pilot:{run_label}",
                    target=r.get("ani_ref") or r.get("nuclear_best_ref") or "",
                    result="; ".join(bits), value=r.get("completeness", ""),
                    verdict_after=verdict, reason=reason, recorded_by=recorded_by)
            n += 1
    return n
