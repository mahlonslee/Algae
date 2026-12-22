"""Pass/fail checks for the positive controls (shortlist slice E).

Each control is a culture of a known alga with a reference genome. After batch 4a the
report compares what the workflow recovered with what the reference says it should:

* the job finished, within the RAM limit;
* a bin of the expected genus came out, not rejected, called host or called non-algal. Its
  genus can come from its 18S or plastid marker, from a 95% whole-genome (ANI) match to a
  published genome, or from an 18S left outside the bin and linked to it;
* its QC tier, completeness, contamination (the duplication euk_qc's tier uses: raw by default) and nuclear size;
* its 18S and plastid naming, and that neither makes it a novelty candidate
  (a known alga must come out as a known species);
* its plastid and mitochondrion, in the bin or as a closed circle.

Each check is PASS, WARN (outside the target but inside the tolerance, or advisory) or
FAIL. A control is FAIL if any check fails, WARN if any warns, NOT_RUN if its job has not
finished. The expected values live in CONTROLS below; ``[report] controls_file`` can
override or add entries (JSON keyed by accession, same fields).

Organelle and plastid-naming checks only warn: organelle recovery and plastid 16S
resolution (poor in diatoms) are not what the controls are meant to gate.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

from .config import ConfigError

PASS, WARN, FAIL, NOT_RUN, INFO = "PASS", "WARN", "FAIL", "NOT_RUN", "INFO"
_SEVERITY = {INFO: 0, PASS: 0, WARN: 1, FAIL: 2}

# Genus names that are the same organisms under another name. PR2 keeps some species under
# their newer genus (Nannochloropsis gaditana is now Microchloropsis gaditana), and the two
# genera's 18S are identical, so the 18S name can stop above genus (the report sees class level).
GENUS_SYNONYMS = {
    "Nannochloropsis": ("Nannochloropsis", "Microchloropsis"),
    "Microchloropsis": ("Microchloropsis", "Nannochloropsis"),
}

# Reference values: nuclear assembly size, plastid and mitochondrial genome length.
# Ranges: "pass" is the target, "warn" the tolerance; outside "warn" fails.
# Completeness and contamination are euk_qc's marker completeness and the duplication its
# tier uses (raw by default since 18 Dec 2026, effective before), after cleaning.
CONTROLS: dict[str, dict] = {
    "SRR37784535": {
        "organism": "Phaeodactylum tricornutum",
        "genus": "Phaeodactylum", "class": "Bacillariophyceae",
        "reference": "CCAP 1055/1 (Bowler et al. 2008): 27.4 Mb nuclear, plastid 117.4 kb, "
                     "mitochondrion 77.4 kb",
        "nuclear_mb": {"pass": [22, 32], "warn": [16, 40]},
        "completeness": {"pass": 85, "warn": 60},
        "contamination": {"pass": 5, "warn": 10},
        "plastid_kb": 117.4, "mito_kb": 77.4,
        # 35.5 kb of the 77.4 kb mitochondrion is one large repeat region (Oudot-Le Secq and
        # Green 2011, PMID 21320580); short reads collapse it, leaving about 42 kb of unique sequence
        "mito_kb_collapsed": 41.9,
        "note": "A diatom. The diploid diatom solver test (T7) reached 79.6% completeness, so the "
                "completeness target is 85 here, not 90. Plastid 16S barely separates diatom ranks, "
                "so its plastid naming is advisory only",
    },
    "ERR13834996": {
        "organism": "Nannochloropsis (aquaculture tank, N. gaditana or N. oceanica)",
        "genus": "Nannochloropsis", "class": "Eustigmatophyceae", "class_level_ok": True,
        "reference": "N. gaditana CCMP526 about 29 Mb, N. oceanica about 29-31 Mb (about 30 chromosomes); "
                     "plastid about 115-118 kb, mitochondrion about 38-42 kb",
        "nuclear_mb": {"pass": [24, 36], "warn": [18, 42]},
        "completeness": {"pass": 90, "warn": 70},
        "contamination": {"pass": 5, "warn": 10},
        "plastid_kb": 117.0, "mito_kb": 40.0,
        "note": "Nannochloropsis and Microchloropsis 18S are identical, so the 18S name may stop above "
                "genus; the plastid 16S names the species",
    },
    "SRR7526649": {
        "organism": "Chlamydomonas reinhardtii",
        "genus": "Chlamydomonas", "class": "Chlorophyceae",
        "reference": "CC-503 v5 / CC-4532 v6: about 111-114 Mb nuclear (17 chromosomes, 64% GC), plastid about 205 kb, "
                     "mitochondrion 15.8 kb (linear)",
        "nuclear_mb": {"pass": [95, 125], "warn": [70, 150]},
        "completeness": {"pass": 90, "warn": 70},
        "contamination": {"pass": 5, "warn": 10},
        "plastid_kb": 205.0, "mito_kb": 15.8,
        "note": "Needs the 150 Mb eukaryote cap of --algae; under Xu's 45 Mb cap it splits (45.9% in "
                "the best bin in solver test T4, 98.3% in one 101 Mb bin with the cap raised)",
    },
    "ERR10493237": {
        "organism": "Chlorella variabilis",
        "genus": "Chlorella", "class": "Trebouxiophyceae",
        "reference": "NC64A (Blanc et al. 2010): 46.2 Mb nuclear (67% GC), plastid about 125 kb, "
                     "mitochondrion about 78 kb",
        "nuclear_mb": {"pass": [38, 52], "warn": [30, 60]},
        "completeness": {"pass": 90, "warn": 70},
        "contamination": {"pass": 5, "warn": 10},
        "plastid_kb": 124.6, "mito_kb": 78.5,
        "note": "Single-end run: skipped unless [run] skip_single_end = false and "
                "[commands] assemble_single is set",
    },
}

GENERIC = {"completeness": {"pass": 90, "warn": 50}, "contamination": {"pass": 5, "warn": 10}}
PLASTID_TOL, MITO_TOL = 0.15, 0.25   # fraction of the reference length

CHECK_COLUMNS = ["job", "organism", "check", "expected", "observed", "result", "detail"]
SUMMARY_COLUMNS = ["job", "organism", "verdict", "fails", "warnings", "bin", "tier", "completeness",
                   "contamination", "nuclear_mb", "nuclear_taxon", "nuclear_novelty", "plastid_taxon",
                   "plastid_novelty", "first_problem"]


def load_controls(path: str | Path | None) -> dict[str, dict]:
    controls = {k: dict(v) for k, v in CONTROLS.items()}
    if not path:
        return controls
    p = Path(os.path.expandvars(os.path.expanduser(str(path))))
    try:
        data = json.loads(p.read_text(encoding="utf-8-sig"))
    except OSError as exc:
        raise ConfigError(f"[report] controls_file: cannot read {p}: {exc}") from None
    except ValueError as exc:
        raise ConfigError(f"[report] controls_file: {p} is not valid JSON: {exc}") from None
    if not isinstance(data, dict) or not all(isinstance(v, dict) for v in data.values()):
        raise ConfigError(f"[report] controls_file: {p} must map accessions to objects")
    for acc, over in data.items():
        merged = dict(controls.get(acc, {}))
        for k, v in over.items():   # nested ranges are merged too: {"completeness": {"pass": 80}}
            merged[k] = {**merged[k], **v} if isinstance(v, dict) and isinstance(merged.get(k), dict) else v
        controls[acc] = merged
    for acc, c in controls.items():
        for k in ("completeness", "contamination", "nuclear_mb"):
            v = c.get(k)
            if v is None:
                continue
            def num(x):
                return isinstance(x, (int, float)) and not isinstance(x, bool)
            ok = isinstance(v, dict) and "pass" in v and "warn" in v
            if ok and k == "nuclear_mb":
                ok = all(isinstance(v[x], list) and len(v[x]) == 2 and all(num(y) for y in v[x])
                         for x in ("pass", "warn"))
            elif ok:
                ok = num(v["pass"]) and num(v["warn"])
            if not ok:
                raise ConfigError(f"[report] controls_file: {acc} {k} needs numbers 'pass' and 'warn'"
                                  + (" as [low, high]" if k == "nuclear_mb" else ""))
    return controls


# --------------------------------------------------------------------------- helpers


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def genus_names(genus: str) -> tuple[str, ...]:
    return GENUS_SYNONYMS.get(genus, (genus,)) if genus else ()


def _tokens(lineage: str) -> list[str]:
    return [x for x in (lineage or "").replace(";", " ").replace("/", " ").split() if x]


def names_genus(text: str, genus: str) -> bool:
    """Whether a lineage (or 'class / genus' short name) names the genus or a synonym."""
    toks = _tokens(text)
    return any(g in toks for g in genus_names(genus))


def _range(v, rng) -> str:
    if v is None:
        return ""
    return PASS if rng["pass"][0] <= v <= rng["pass"][1] else WARN if rng["warn"][0] <= v <= rng["warn"][1] else FAIL


def _min(v, lim) -> str:
    return PASS if v >= lim["pass"] else WARN if v >= lim["warn"] else FAIL


def _max(v, lim) -> str:
    return PASS if v <= lim["pass"] else WARN if v <= lim["warn"] else FAIL


NOVELTY_ORDER = ["known_species", "new_species_candidate", "new_genus_candidate", "new_family_candidate",
                 "new_order_candidate", "new_class_or_deeper"]


def _novelty(call: str) -> str:
    if call == "known_species":
        return PASS
    if call == "new_species_candidate":
        return WARN
    if call in NOVELTY_ORDER:
        return FAIL
    return WARN   # no call (no reference hit, not placed)


def _stops_above_class(lineage: str) -> bool:
    """Whether a 9-rank lineage names neither a class nor a genus (the LCA of tied hits
    stopped above the class, e.g. at 'Gyrista')."""
    parts = (lineage or "").split(";")

    def named(i):
        return len(parts) > i and bool(parts[i]) and not parts[i].endswith("_X")
    return bool(lineage) and not named(4) and not named(7)


def genus_evidence(r: dict, genus: str) -> list[str]:
    """What names the bin as the genus: its own markers, its whole genome, or a linked 18S."""
    out = []
    if names_genus(r.get("nuclear_taxon", ""), genus):
        out.append("18S")
    if names_genus(r.get("plastid_taxon", ""), genus):
        out.append("plastid marker")
    known = r.get("ani_call") == "known_species" and r.get("ani_organism", "")
    if known and names_genus(known, genus):     # 95% ANI or more over 25% of the bin
        out.append(f"whole-genome match, {r.get('ani', '')}% ANI to {known}")
    # An 18S outside the bin is weaker evidence: it does not count against the bin's own genome.
    if names_genus(r.get("linked_18S_taxon", ""), genus) and not (known and not names_genus(known, genus)):
        out.append("linked 18S")
    return out


def _target_bin(rows: list[dict], genus: str, cls: str, class_level_ok: bool = False) -> dict | None:
    """The best nuclear bin of the expected genus: not rejected; a bin named as the genus (see
    genus_evidence) before one whose 18S only stops at the expected class; then best tier, then
    completeness. Where a class-level 18S is expected for the genus (class_level_ok), the two
    count the same: best tier, then completeness, then the genus-named bin.
    The 18S check grades a class-only match."""
    tiers = ["HQ", "MQ", "LQ", "unscored"]

    def match(r) -> int | None:   # 0 named as the genus, 1 class only, None no match
        if genus_evidence(r, genus):
            return 0
        tax = r.get("nuclear_taxon", "")
        if cls and cls in _tokens(tax) and "/" not in tax:
            return 1
        return None
    cands = [(m, r) for r in rows if r.get("kind") == "nuclear_bin" and r.get("tier") != "rejected"
             for m in [match(r)] if m is not None]
    def key(mr):
        m, r = mr
        quality = (tiers.index(r["tier"]) if r.get("tier") in tiers else 9, -(_f(r.get("completeness")) or -1))
        return quality + (m,) if class_level_ok else (m,) + quality
    cands.sort(key=key)
    cands = [r for _, r in cands]
    return cands[0] if cands else None


# --------------------------------------------------------------------------- one control


def check_control(acc: str, exp: dict | None, sample: dict, rows: list[dict], max_ram_gb: float | None,
                  job_info: dict | None = None) -> tuple[dict, list[dict]]:
    """(summary row, check rows) for one control job."""
    exp = exp or {}
    genus = exp.get("genus") or sample.get("expected_genus", "")
    cls = exp.get("class", "")
    organism = exp.get("organism") or genus
    checks: list[dict] = []

    def add(check, expected, observed, result, detail=""):
        checks.append({"job": acc, "organism": organism, "check": check, "expected": expected,
                       "observed": "" if observed is None else observed, "result": result, "detail": detail})

    status = sample.get("status", "")
    if status != "done":
        detail = ""
        if status == "failed":
            detail = f"failed at {sample.get('failed_step') or '?'}: {sample.get('error', '')}"
        elif status == "skipped":
            detail = exp.get("note", "skipped")
        add("job finished", "done", status or "not started", FAIL if status == "failed" else NOT_RUN, detail)
        return _summary(acc, organism, checks, None, sample), checks
    add("job finished", "done", "done", PASS, f"{sample.get('total_h', '')} h")

    ram = _f(sample.get("peak_ram_gb"))
    if ram is not None and max_ram_gb:
        add("peak RAM", f"<= {max_ram_gb:g} GB", f"{ram:g} GB", PASS if ram <= max_ram_gb * 1.05 else WARN,
            "" if ram <= max_ram_gb * 1.05 else "over [run] max_ram_gb: the machine may have paged")

    b = _target_bin(rows, genus, cls, bool(exp.get("class_level_ok")))
    if b is None:
        best = next((r for r in rows if r.get("kind") == "nuclear_bin" and r.get("tier") != "rejected"), None)
        seen = (best.get("nuclear_taxon") or best.get("plastid_taxon") or best.get("qc_lineage") or "unnamed") \
            if best else "no bin passed QC"
        add("expected genus recovered", genus, seen, FAIL,
            "no non-rejected bin is named as the expected genus")
        return _summary(acc, organism, checks, None, sample), checks
    named_by = genus_evidence(b, genus)
    add("expected genus recovered", genus, b["bin"], PASS, "named by " + "; ".join(named_by) if named_by else "")

    if b.get("call") in ("host", "not_algal"):
        add("called an alga", "alga", b["call"], FAIL, b.get("reasons", ""))

    tier = b.get("tier", "")
    add("QC tier", "HQ", tier, PASS if tier == "HQ" else WARN if tier == "MQ" else FAIL,
        "" if tier == "HQ" else "HQ needs completeness >= 90, duplication < 5 and a nuclear rRNA")

    lim = exp.get("completeness", GENERIC["completeness"])
    comp = _f(b.get("completeness"))
    add("completeness %", f">= {lim['pass']:g} (fail < {lim['warn']:g})", b.get("completeness", ""),
        _min(comp, lim) if comp is not None else WARN, "" if comp is not None else "not graded")

    lim = exp.get("contamination", GENERIC["contamination"])
    cont = _f(b.get("contamination"))
    add("contamination %", f"<= {lim['pass']:g} (fail > {lim['warn']:g})", b.get("contamination", ""),
        _max(cont, lim) if cont is not None else WARN, "" if cont is not None else "not graded")

    if exp.get("nuclear_mb"):
        rng = exp["nuclear_mb"]
        mb = _f(b.get("nuclear_mb"))
        add("nuclear size Mb", f"{rng['pass'][0]:g}-{rng['pass'][1]:g} (fail outside {rng['warn'][0]:g}-"
            f"{rng['warn'][1]:g})", b.get("nuclear_mb", ""), _range(mb, rng) if mb is not None else WARN,
            exp.get("reference", ""))

    # 18S: named as the genus, and a known species under the cut-offs in use
    tax = b.get("nuclear_taxon", "")
    ltax = b.get("linked_18S_taxon", "")
    if not tax and ltax:
        where = f"{b.get('linked_18S_identity', '')}% identity; the 18S is outside the bin, linked to it in the assembly graph"
        if names_genus(ltax, genus):
            add("18S names the genus", genus, f"{ltax} (linked)", PASS, where)
        elif "/" not in ltax and cls and cls in _tokens(ltax):
            add("18S names the genus", genus, f"{ltax} (linked)", PASS if exp.get("class_level_ok") else WARN,
                where + "; its name stops above genus")
        else:
            add("18S names the genus", genus, f"{ltax} (linked)", WARN, where + "; it names another group")
    elif not tax:
        add("18S names the genus", genus, "no 18S", WARN, "no nuclear 18S placed; HQ needs an rRNA")
    elif names_genus(tax, genus):
        add("18S names the genus", genus, tax, PASS, f"{b.get('nuclear_identity', '')}% identity")
    elif "/" not in tax and cls and cls in _tokens(tax):
        add("18S names the genus", genus, tax, PASS if exp.get("class_level_ok") else WARN,
            "the 18S name stops above genus" + (" (expected for this genus)" if exp.get("class_level_ok") else ""))
    elif _stops_above_class(b.get("lineage_18S", "")):
        add("18S names the genus", genus, tax, WARN, "the 18S name stops above genus (above the class)")
    else:
        add("18S names the genus", genus, tax, FAIL, "the 18S names another genus")
    if tax:
        nov = b.get("nuclear_novelty", "")
        add("18S novelty call", "known_species", nov, _novelty(nov),
            f"{b.get('nuclear_identity', '')}% to {b.get('nuclear_best_ref', '')}".strip())

    ptax = b.get("plastid_taxon", "")
    pm = b.get("plastid_marker", "") or "plastid"
    if not ptax:
        add("plastid marker names the genus", genus, "none", WARN, "no rbcL or plastid 16S placed in the bin")
    else:
        ok = names_genus(ptax, genus) or (cls and cls in _tokens(ptax) and "/" not in ptax)
        add("plastid marker names the genus", genus, f"{ptax} ({pm})", PASS if ok else WARN,
            "" if ok else "plastid names another genus: check for a second alga or a reference gap")
        pnov = b.get("plastid_novelty", "")
        r = _novelty(pnov)
        add("plastid novelty call", "known_species", pnov, WARN if r == FAIL else r,
            "" if r == PASS else "advisory: a plastid novelty gap is often a reference gap")

    if b.get("novel_candidate") == "yes":
        add("not a novelty candidate", "no", "yes", FAIL,
            f"a known alga came out as {b.get('novelty', '')}: the cut-offs or references are wrong for it")
    elif (b.get("call") or "").startswith("new_"):
        # [report] novelty_needs_genome held the marker claim back for want of a genome check; the
        # markers still call a known alga new, so their cut-offs or references are still suspect
        add("not a novelty candidate", "no", "held: markers only", WARN,
            f"markers call a known alga {b.get('novelty', '')}; not counted without a genome check")
    else:
        add("not a novelty candidate", "no", "no", PASS)

    _organelle(add, "plastid", exp.get("plastid_kb"), _f(b.get("plastid_kb")), PLASTID_TOL, rows, genus, b)
    _organelle(add, "mitochondrion", exp.get("mito_kb"), _f(b.get("mito_kb")), MITO_TOL, rows, genus, b,
               collapsed_kb=exp.get("mito_kb_collapsed"))

    others = [r for r in rows if r.get("novel_candidate") == "yes" and r is not b]
    if others:
        add("other novelty candidates in the sample", "", ", ".join(f"{r['bin']} ({r.get('novelty', '')})"
                                                              for r in others), INFO,
            "not failures: a culture can carry other eukaryotes; look at them")
    return _summary(acc, organism, checks, b, sample), checks


def _organelle(add, what, ref_kb, got_kb, tol, rows, genus, b=None, collapsed_kb=None):
    """In the bin, plus what the organelle track paired with the bin; else (plastid only)
    a closed circle named as the genus by its plastid marker. collapsed_kb: the genome's
    length with its large repeats counted once, as a short-read assembly gives it; it
    lowers the bottom of the range."""
    if not ref_kb:
        return
    b = b or {}
    lo, hi = ref_kb * (1 - tol), ref_kb * (1 + tol)
    exp = f"{lo:.0f}-{hi:.0f} kb (reference {ref_kb:g})"
    if collapsed_kb:
        lo = min(lo, collapsed_kb * (1 - tol))
        exp = f"{lo:.0f}-{hi:.0f} kb (reference {ref_kb:g}, {collapsed_kb:g} with its repeats collapsed)"
    paired_kb = _f(b.get("paired_plastid_kb" if what == "plastid" else "paired_mito_kb")) or 0.0
    total = (got_kb or 0.0) + paired_kb
    where = " + ".join(x for x in ((f"{got_kb:g} kb in the bin" if got_kb else ""),
                                    (f"{paired_kb:g} kb paired" if paired_kb else "")) if x)
    ok = [x for x in (got_kb, paired_kb, total) if x and lo <= x <= hi]
    if ok:
        detail = "" if not paired_kb else "the organelle track paired a separate organelle bin with this bin"
        if got_kb and paired_kb and lo <= got_kb <= hi and lo <= paired_kb <= hi and not lo <= total <= hi:
            detail = "in the bin and paired copies each fit, but not their sum: probably two copies of one organelle"
        elif got_kb and paired_kb and not lo <= total <= hi:
            detail = ("the copy in the bin fits" if lo <= got_kb <= hi else "the paired copy fits") + \
                     "; the other is extra sequence"
        add(f"{what} recovered", exp, where, PASS, detail)
        return
    circle = None
    if what == "plastid" and not paired_kb:
        named = [r for r in rows if r.get("kind") in ("organelle_circle", "organelle_fragment")
                 and names_genus(r.get("plastid_taxon", ""), genus)]

        def fit(r):   # one that fits the reference first, then one not measured, then the closest
            ckb = _f(r.get("organelle_kb"))
            if ckb is None:
                return (1, 0.0)
            t = ckb + (got_kb or 0.0)
            return (0 if lo <= t <= hi else 2, abs(t - ref_kb))
        circle = min(named, key=fit) if named else None
    if circle is not None:
        ckb = _f(circle.get("organelle_kb"))
        if ckb is None:
            add(f"{what} recovered", exp, f"closed circle {circle['bin']}", PASS,
                "plastid came out as its own circle, named as the genus (its length is not measured)")
        elif lo <= ckb + (got_kb or 0.0) <= hi:
            add(f"{what} recovered", exp, f"{circle['bin']}, {ckb:g} kb, named as the genus", PASS,
                "plastid came out on its own and was not paired, but its marker names the genus")
        else:
            add(f"{what} recovered", exp, f"{circle['bin']}, {ckb:g} kb, named as the genus", WARN,
                "partial or fragmented" if ckb < lo else "longer than the reference")
    elif total:
        add(f"{what} recovered", exp, where, WARN,
            "partial or fragmented" if total < lo else "longer than the reference: duplicates or a second organism")
    else:
        add(f"{what} recovered", exp, "not found", WARN,
            "not in the bin and nothing paired with it"
            + (" and no closed circle named as the genus" if what == "plastid" else ""))


def _summary(acc, organism, checks, b, sample) -> dict:
    results = [c["result"] for c in checks]
    if NOT_RUN in results:
        verdict = NOT_RUN
    elif FAIL in results:
        verdict = FAIL
    elif WARN in results:
        verdict = WARN
    else:
        verdict = PASS
    first = next((c for c in checks if c["result"] == FAIL), None) or \
        next((c for c in checks if c["result"] in (WARN, NOT_RUN)), None)
    b = b or {}
    return {
        "job": acc, "organism": organism, "verdict": verdict,
        "fails": results.count(FAIL), "warnings": results.count(WARN),
        "bin": b.get("bin", ""), "tier": b.get("tier", ""), "completeness": b.get("completeness", ""),
        "contamination": b.get("contamination", ""), "nuclear_mb": b.get("nuclear_mb", ""),
        "nuclear_taxon": b.get("nuclear_taxon", ""), "nuclear_novelty": b.get("nuclear_novelty", ""),
        "plastid_taxon": b.get("plastid_taxon", ""), "plastid_novelty": b.get("plastid_novelty", ""),
        "first_problem": (f"{first['check']}: {first['observed']}" + (f" ({first['detail']})" if first["detail"] else ""))
        if first else "",
    }


# --------------------------------------------------------------------------- all controls


def check_controls(samples: list[dict], bins: list[dict], controls: dict[str, dict],
                   max_ram_gb: float | None) -> dict:
    """Checks for every slice E job in the report, plus the batch verdict."""
    by_job: dict[str, list[dict]] = {}
    for b in bins:
        by_job.setdefault(b["job"], []).append(b)
    summaries, checks = [], []
    for s in samples:
        if not (s.get("slice") or "").startswith("E"):
            continue
        summ, ch = check_control(s["job"], controls.get(s["job"]), s, by_job.get(s["job"], []), max_ram_gb)
        summaries.append(summ)
        checks.extend(ch)
    verdicts = [x["verdict"] for x in summaries]
    ran = [v for v in verdicts if v != NOT_RUN]
    if not summaries:
        batch = "NO_CONTROLS"
    elif FAIL in verdicts:
        batch = FAIL
    elif not ran:
        batch = NOT_RUN
    else:
        batch = WARN if WARN in ran else PASS
    line = {
        "NO_CONTROLS": "No positive controls (slice E) in this selection.",
        FAIL: "FAIL: at least one positive control failed. Fix the cause before running the rest of the pilot.",
        NOT_RUN: "Not run yet: no positive control has finished.",
        WARN: "PASS with warnings: every finished control recovered its alga; read the warnings.",
        PASS: "PASS: every finished control recovered its alga within tolerance.",
    }[batch]
    if summaries and batch != NOT_RUN and len(ran) < len(verdicts):
        line += f" {len(ran)} of {len(verdicts)} controls finished; the others are not counted."
    return {"verdict": batch, "line": line, "controls": summaries, "checks": checks}
