"""The sightings log: what a job saw but could not finish, written down for later work and for others.

The pipeline is tuned for algal genomes it can assemble whole at the read cap. Other organisms
in the same samples are still worth recording when the evidence is already in hand: a giant
genome seen at low depth, a non-algal eukaryote, an alga too incomplete to keep, a plastid or
mitochondrion whose nuclear genome was never recovered. This module reads what the job already
produced (no new tool runs) and writes, per job, ``<results>/<job>/sightings/``:

* ``sightings.tsv``    one row per sighting (columns: SIGHTING_COLUMNS)
* ``sightings.fa.gz``  the contigs of the solver's parked shards listed there (kept bins and
                       organelles are archived anyway, so the table points to them instead)

and, across jobs, ``pilot_sightings.tsv`` beside the report.

What counts as a sighting:

* ``parked_shard``: a bin the solver set aside (``unified_manifest.json`` ``parked_shards``) of at
  least ``[sightings] min_shard_mb``, with the solver's reason.
* ``qc_bin``: a bin that went through the eukaryote check and is not an in-scope algal genome:
  an alga graded below ``[sightings] keep_tiers``, a non-algal or undetermined eukaryote, a host
  bin, or a bin that is mostly not eukaryotic.
* ``orphan_organelle``: a plastid or mitochondrion of at least ``[sightings] min_organelle_kb``
  that was not paired with any nuclear bin, which usually means its nuclear genome was too big,
  too shallow or too mixed to assemble.
* ``at_ceiling``: a kept bin within 5% of its size ceiling (package 4), possibly cut short.

Derived columns, all rough and labelled as estimates:

* ``est_genome_mb``: nuclear bp / completeness, when completeness is at least 10%.
* ``gbp_for_20x``: the sequencing of this sample that would give the organism 20x, from its
  depth and the bases assembled (depth scales with sequencing at a fixed abundance).

Pure standard library. Never raises into the runner: a job's results are worth more than its log.
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import logging
import math
import shutil
from pathlib import Path

from .system import atomic_write_text

log = logging.getLogger("pilot_runner")

SIGHTING_COLUMNS = [
    "job", "sighting", "category", "name", "bp", "n_contigs", "n50", "depth", "tier", "alga_call",
    "lineage", "completeness", "duplication", "est_genome_mb", "sample_gbp", "gbp_for_20x",
    "euk_markers_present", "euk_dup_frac", "circular", "reason", "flags", "fasta",
]
ALGAL_CALLS = ("alga", "algal_lineage_no_plastid", "plastid_bearing_unplaced")   # euk_qc alga_call
ORGANELLE_TYPES = ("plastid", "mitochondrion")
DEFAULTS = {"enabled": True, "min_shard_mb": 1.0, "min_organelle_kb": 15.0, "keep_tiers": ["HQ", "MQ"],
            "max_fasta_mb": 500.0}


def _f(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _read_tsv(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _read_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def path_depths(paths_tsv: Path) -> dict[str, float]:
    """Length-weighted median unitig depth of each bin, from a solver paths file
    (contig<TAB>uid±:length:depth:flag,...; the contig is named <bin>_c<j>_len...)."""
    per: dict[str, list[tuple[float, int]]] = {}
    if not paths_tsv.is_file():
        return {}
    with open(paths_tsv, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            name, _, segs = line.rstrip("\n").partition("\t")
            b = name.rsplit("_c", 1)[0] if "_c" in name else name
            for seg in segs.split(","):
                parts = seg.split(":")
                if len(parts) >= 3:
                    L, d = _f(parts[1]), _f(parts[2])
                    if L and d is not None:
                        per.setdefault(b, []).append((d, int(L)))
    out = {}
    for b, xs in per.items():
        xs.sort()
        half, acc = sum(L for _, L in xs) / 2, 0
        for d, L in xs:
            acc += L
            if acc >= half:
                out[b] = round(d, 2)
                break
    return out


def sample_gbp(job) -> float | None:
    """Bases the job assembled: each run up to its share of the cap."""
    tot = 0.0
    for r in getattr(job, "runs", []):
        cap = _f(getattr(r, "cap_gbp", None))
        have = _f(getattr(r, "gbp_total", None))
        tot += min(x for x in (cap, have) if x is not None) if (cap or have) else 0.0
    return round(tot, 3) if tot > 0 else None


def _derive(row: dict, gbp: float | None) -> None:
    comp, bp = _f(row.get("completeness")), _f(row.get("bp"))
    if comp and comp >= 10 and bp:
        row["est_genome_mb"] = round(bp / (comp / 100) / 1e6, 1)
    d = _f(row.get("depth"))
    if gbp and d and d > 0:
        row["gbp_for_20x"] = round(gbp * 20 / d, 1)
    row["sample_gbp"] = gbp if gbp else ""


def _qc_category(q: dict, keep_tiers) -> str | None:
    """Why a checked bin is out of scope, or None for an in-scope algal genome."""
    call, tier = q.get("alga_call", ""), q.get("tier", "")
    if q.get("host_veto"):
        return "host"
    if call in ALGAL_CALLS:
        return None if tier in keep_tiers else "alga_incomplete"
    ef = _f(q.get("eukaryote_fraction"))
    if ef is not None and ef < 0.5:
        return "mostly_not_eukaryote"
    return "non_algal_eukaryote" if call == "not_algal" else "eukaryote_undetermined"


def collect(job, bins_dir: Path, qc_dir: Path, settings: dict | None = None,
            shards_dir: Path | None = None) -> tuple[list[dict], list[tuple[str, Path]]]:
    """-> (sighting rows, [(shard name, FASTA path)] for the parked shards listed).

    bins_dir: the solver's output (scratch bin step or the archived ``bins`` folder).
    qc_dir: the qc step's folder (holding euk_qc/ and organelles/).
    shards_dir: the solver's unbinned_shards/ (scratch only; not archived)."""
    s = {**DEFAULTS, **(settings or {})}
    name = getattr(job, "name", str(job))
    gbp = sample_gbp(job)
    man = _read_json(bins_dir / "unified_manifest.json")
    rows: list[dict] = []
    fasta: list[tuple[str, Path]] = []

    # 1. the solver's parked shards
    pdepth = path_depths(bins_dir / "parked.paths.tsv")
    if shards_dir is None:
        shards_dir = bins_dir / "unbinned_shards"
    for b, m in sorted((man.get("parked_shards") or {}).items()):
        bp = _f(m.get("bp")) or 0
        if bp < float(s["min_shard_mb"]) * 1e6:
            continue
        two = m.get("may_hold_two_eukaryotes")
        f = shards_dir / f"{b}.fa"
        row = {"job": name, "sighting": "parked_shard", "category": "set_aside_by_solver", "name": b,
               "bp": int(bp), "n_contigs": m.get("n_contigs", ""), "n50": m.get("n50", ""),
               "depth": pdepth.get(b, ""), "circular": m.get("n_circular", ""),
               "reason": m.get("reason", ""),
               "flags": f"may_hold_two_eukaryotes {json.dumps(two)}" if two else ""}
        if f.is_file():
            fasta.append((b, f))
        rows.append(row)

    # 2. checked bins that are not in-scope algal genomes
    kdepth = path_depths(bins_dir / "contigs.paths.tsv")
    mbins = man.get("bins") or {}
    for q in _read_tsv(qc_dir / "euk_qc" / "summary.tsv"):
        cat = _qc_category(q, s["keep_tiers"])
        if cat is None:
            continue
        b = q.get("bin", "")
        mb = mbins.get(b, {})
        sc = mb.get("size_ceiling") or {}
        rows.append({"job": name, "sighting": "qc_bin", "category": cat, "name": b,
                     "bp": q.get("nuclear_bp") or q.get("input_bp", ""),
                     "n_contigs": q.get("nuclear_contigs", ""), "n50": mb.get("n50", ""),
                     "depth": q.get("nuclear_depth") or kdepth.get(b, ""), "tier": q.get("tier", ""),
                     "alga_call": q.get("alga_call", ""), "lineage": q.get("lineage", ""),
                     "completeness": q.get("completeness", ""), "duplication": q.get("duplication", ""),
                     "euk_markers_present": sc.get("euk_present", ""), "euk_dup_frac": sc.get("euk_dup_frac", ""),
                     "reason": q.get("reasons", ""), "flags": q.get("flags", ""),
                     "fasta": f"bins/kept_bins/{b}.fa"})

    # 3. organelles with no nuclear partner
    for o in _read_tsv(qc_dir / "organelles" / "organelles.tsv"):
        if o.get("category") not in ORGANELLE_TYPES or o.get("paired_bin"):
            continue
        bp = _f(o.get("bp")) or 0
        if bp < float(s["min_organelle_kb"]) * 1e3:
            continue
        rows.append({"job": name, "sighting": "orphan_organelle", "category": o["category"],
                     "name": o.get("file", ""), "bp": int(bp), "n_contigs": o.get("contigs", ""),
                     "depth": o.get("depth", ""), "lineage": o.get("lineage", ""),
                     "circular": o.get("circular", ""),
                     "reason": "no nuclear bin paired: its genome was not assembled",
                     "flags": o.get("flags", ""), "fasta": f"qc/organelles/ (file {o.get('file', '')})"})

    # 4. kept bins at their size ceiling
    for b, mb in sorted(mbins.items()):
        sc = mb.get("size_ceiling") or {}
        ceil, bp = _f(sc.get("ceiling_mb")), _f(mb.get("bp"))
        if ceil and bp and bp >= 0.95 * ceil * 1e6:
            rows.append({"job": name, "sighting": "at_ceiling", "category": "possibly_cut_short", "name": b,
                         "bp": int(bp), "n_contigs": mb.get("n_contigs", ""), "n50": mb.get("n50", ""),
                         "depth": kdepth.get(b, ""), "euk_markers_present": sc.get("euk_present", ""),
                         "euk_dup_frac": sc.get("euk_dup_frac", ""),
                         "reason": f"within 5% of its {ceil:g} Mb ceiling (confirmed={sc.get('euk_confirmed')})",
                         "fasta": f"bins/kept_bins/{b}.fa"})

    for r in rows:
        _derive(r, gbp)
    return rows, fasta


def tsv(rows: list[dict]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, SIGHTING_COLUMNS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow({k: str(r.get(k, "")).replace("\t", " ").replace("\n", " ") for k in SIGHTING_COLUMNS})
    return buf.getvalue()


def write_job(job, bins_dir: Path, qc_dir: Path, out: Path, settings: dict | None = None,
              shards_dir: Path | None = None) -> int | None:
    """Write <out>/sightings.tsv (and sightings.fa.gz). Returns the number of sightings,
    or None when it could not be done (logged, never raised)."""
    s = {**DEFAULTS, **(settings or {})}
    if not s["enabled"]:
        return None
    try:
        rows, fasta = collect(job, bins_dir, qc_dir, s, shards_dir)
        out.mkdir(parents=True, exist_ok=True)
        cap, written = float(s["max_fasta_mb"]) * 1e6, 0
        saved = set()
        if fasta:
            tmp = out / "sightings.fa.gz.tmp"
            with gzip.open(tmp, "wb", compresslevel=6) as dst:
                for b, f in sorted(fasta, key=lambda t: t[1].stat().st_size):
                    size = f.stat().st_size
                    if written + size > cap:
                        continue
                    with open(f, "rb") as src:
                        shutil.copyfileobj(src, dst)
                    written += size
                    saved.add(b)
            tmp.replace(out / "sightings.fa.gz")
        for r in rows:
            if r["sighting"] == "parked_shard":
                r["fasta"] = "sightings/sightings.fa.gz" if r["name"] in saved else "not kept"
        atomic_write_text(out / "sightings.tsv", tsv(rows))
        return len(rows)
    except Exception as exc:   # a sightings log must never cost a job
        log.warning("%s: could not write the sightings log (%s)", getattr(job, "name", job), exc)
        return None


def write_all(results_dir: Path, jobs, out_dir: Path) -> Path | None:
    """Gather every job's sightings.tsv into <out_dir>/pilot_sightings.tsv."""
    rows = []
    for job in jobs:
        rows += _read_tsv(results_dir / getattr(job, "name", str(job)) / "sightings" / "sightings.tsv")
    try:
        atomic_write_text(out_dir / "pilot_sightings.tsv", tsv(rows))
    except OSError as exc:
        log.warning("report: could not update pilot_sightings.tsv (%s)", exc)
        return None
    return out_dir / "pilot_sightings.tsv"
