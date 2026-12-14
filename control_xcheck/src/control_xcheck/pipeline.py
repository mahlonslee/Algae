"""Profiling genomes with the independent tools and comparing them with euk_qc and the references."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from . import parsers, tools
from .controls import CONTROLS, ODB, SPECIES_AF, SPECIES_ANI, TOLERANCE

AGREE, NEAR, DISAGREE, INFO, MISSING = "AGREE", "NEAR", "DISAGREE", "INFO", "MISSING"


# --------------------------------------------------------------------------- one genome

def profile(fasta: Path, out: Path, ctrl: dict, refs: list[Path], threads: int, steps: set[str],
            timeout_h: float | None = None) -> dict:
    """Every tool on one genome (a bin or a reference). Cached in out/profile.json, per step."""
    out.mkdir(parents=True, exist_ok=True)
    cache = out / "profile.json"
    prof = json.loads(cache.read_text()) if cache.is_file() else {}
    lengths = parsers.contig_lengths(fasta)
    if "bp" not in prof:
        gc, n50 = parsers.gc_and_n50(fasta)
        prof.update({"fasta": str(fasta), "bp": sum(lengths.values()), "contigs": len(lengths),
                     "gc": gc, "n50": n50})
    if "skani" in steps and refs and "skani" not in prof:
        r = tools.run_skani(refs, fasta, out / "skani", threads)
        if r is not None:
            prof["skani"] = r
    if "tiara" in steps and "tiara" not in prof:
        r = tools.run_tiara(fasta, out / "tiara", threads, lengths, timeout_h)
        if r is not None:
            prof["tiara"] = r
    if "compleasm" in steps and "compleasm" not in prof:
        r = tools.run_compleasm(fasta, out / "compleasm", ctrl["lineages"], ODB, threads, timeout_h)
        if r and all(parsers.lineage_key(r, lin) for lin in ctrl["lineages"]):
            prof["compleasm"] = r
    if "eukcc" in steps and "eukcc" not in prof:
        r = tools.run_eukcc(fasta, out / "eukcc", threads, ctrl.get("eukcc_clade"), timeout_h)
        if r is not None:
            prof["eukcc"] = r
    cache.write_text(json.dumps(prof, indent=1))
    return prof


def compleasm_values(prof: dict, lineage: str) -> tuple[float | None, float | None]:
    c = prof.get("compleasm") or {}
    k = parsers.lineage_key(c, lineage)
    return (c[k]["complete"], c[k]["duplicated"]) if k else (None, None)


def best_reference(prof: dict) -> dict | None:
    """The reference this genome matches best: highest ANI x share of the genome aligned."""
    hits = [h for h in prof.get("skani") or [] if h.get("ani") is not None]
    if not hits:
        return None
    return max(hits, key=lambda h: (h["ani"] or 0) * (h["af_query"] or 0))


# --------------------------------------------------------------------------- comparisons

def _f(v) -> float | None:
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def _cmp(a: float | None, b: float | None, tol: dict) -> str:
    if a is None or b is None:
        return MISSING
    d = abs(a - b)
    return AGREE if d <= tol["agree"] else NEAR if d <= tol["warn"] else DISAGREE


def independent_tier(complete: float | None, contamination: float | None) -> str:
    """euk_qc's tier rule on the independent numbers (compleasm completeness, EukCC contamination).
    The rRNA requirement for HQ is not applied: no tool here looks for rRNA."""
    if complete is None or contamination is None:
        return ""
    if complete >= 90 and contamination < 5:
        return "HQ"
    if complete >= 50 and contamination <= 10:
        return "MQ"
    return "LQ"


def bin_row(job: str, ctrl: dict, name: str, prof: dict, refs: dict[str, dict], qc: dict | None) -> dict:
    """One row of xcheck_bins.tsv: the independent numbers, the reference's, euk_qc's, and the checks."""
    lin = ctrl["grade_lineage"]
    comp, dup = compleasm_values(prof, lin)
    ecomp, edup = compleasm_values(prof, "eukaryota")
    eukcc = prof.get("eukcc") or {}
    tia = prof.get("tiara") or {}
    hit = best_reference(prof)
    ref = None
    if hit:
        ref = next((r for r in refs.values() if Path(r["meta"]["fasta"]).name == Path(hit["ref"]).name), None)
    rcomp = compleasm_values(ref["profile"], lin)[0] if ref else None
    row = {
        "job": job, "organism": ctrl["organism"], "bin": name, "bp": prof.get("bp"),
        "contigs": prof.get("contigs"), "gc": prof.get("gc"), "n50": prof.get("n50"),
        "ref": ref["meta"]["accession"] if ref else "", "ref_organism": ref["meta"]["organism"] if ref else "",
        "ani": hit["ani"] if hit else None, "af_bin": hit["af_query"] if hit else None,
        "af_ref": hit["af_ref"] if hit else None,
        f"compleasm_{lin}": comp, f"compleasm_{lin}_dup": dup,
        "compleasm_eukaryota": ecomp, "compleasm_eukaryota_dup": edup,
        f"ref_compleasm_{lin}": rcomp,
        "completeness_vs_ref": round(100 * comp / rcomp, 1) if comp is not None and rcomp else None,
        "eukcc_completeness": eukcc.get("completeness"), "eukcc_contamination": eukcc.get("contamination"),
        "eukcc_lineage": eukcc.get("lineage", ""),
        "ref_eukcc_completeness": (ref["profile"].get("eukcc") or {}).get("completeness") if ref else None,
        **{k: v for k, v in tia.items()},
        "independent_tier": independent_tier(comp, eukcc.get("contamination")),
    }
    if hit:
        same = (hit["ani"] or 0) >= SPECIES_ANI and (hit["af_query"] or 0) >= SPECIES_AF
        row["species_call"] = "same_species" if same else "related" if (hit["af_query"] or 0) >= SPECIES_AF else "no_match"
    else:
        row["species_call"] = "no_match" if prof.get("skani") is not None else ""
    if qc:
        inp = _f(qc.get("input_bp"))
        prok = _f(qc.get("removed_prokaryote_bp"))
        row.update({
            "euk_qc_tier": qc.get("tier", ""), "euk_qc_completeness": _f(qc.get("completeness")),
            "euk_qc_duplication": _f(qc.get("duplication")),
            # before cleaning: the same input compleasm sees
            "euk_qc_completeness_before": _f(qc.get("completeness_before")),
            "euk_qc_duplication_before": _f(qc.get("duplication_before")),
            "euk_qc_nuclear_rrna": qc.get("nuclear_rrna", ""),
            "euk_qc_duplication_effective": _f(qc.get("duplication_effective")),
            "euk_qc_nuclear_bp": _f(qc.get("nuclear_bp")),
            "euk_qc_prokaryote_pct": round(100 * prok / inp, 2) if inp and prok is not None else None,
            "euk_qc_alga_call": qc.get("alga_call", ""), "euk_qc_lineage": qc.get("lineage", ""),
        })
    return row


def checks(row: dict, ctrl: dict) -> list[dict]:
    """The cross-checks on one bin: does each independent tool agree with euk_qc, and with the reference?"""
    lin = ctrl["grade_lineage"]
    out = []

    def add(check, ours, theirs, result, note=""):
        out.append({"job": row["job"], "bin": row["bin"], "check": check, "euk_qc": "" if ours is None else ours,
                    "independent": "" if theirs is None else theirs, "result": result, "note": note})

    sc = row.get("species_call", "")
    add("species (skani vs published genome)", "", f"{row.get('ref', '')} ANI {row.get('ani')} AF bin {row.get('af_bin')}",
        AGREE if sc == "same_species" else MISSING if not sc else DISAGREE,
        f"same species needs ANI >= {SPECIES_ANI:g} over >= {SPECIES_AF:g}% of the bin")
    add("reference recovered (skani AF of the reference)", "", row.get("af_ref"), INFO,
        "share of the published genome (organelles included) that the bin covers")
    # compleasm runs on the bin as the solver wrote it, so it is compared with euk_qc's numbers
    # before cleaning when the summary has them.
    cb = row.get("euk_qc_completeness_before")
    c_ours = cb if cb is not None else row.get("euk_qc_completeness")
    add(f"completeness ({lin}_{ODB})", c_ours, row.get(f"compleasm_{lin}"),
        _cmp(c_ours, row.get(f"compleasm_{lin}"), TOLERANCE["completeness"]),
        "euk_qc (bm-scg scanner + HMMER) " + ("before cleaning" if cb is not None else "after cleaning")
        + f" vs compleasm on the bin; euk_qc after cleaning: {_fmt(row.get('euk_qc_completeness'))}")
    add("completeness vs the published genome", "", row.get("completeness_vs_ref"), INFO,
        "compleasm on the bin as % of compleasm on the reference: the share of what is findable")
    db = row.get("euk_qc_duplication_before")
    d_ours = db if db is not None else row.get("euk_qc_duplication")
    add(f"duplication ({lin}_{ODB})", d_ours, row.get(f"compleasm_{lin}_dup"),
        _cmp(d_ours, row.get(f"compleasm_{lin}_dup"), TOLERANCE["duplication"]),
        ("before" if db is not None else "after") + " cleaning")
    add("contamination (EukCC)", row.get("euk_qc_duplication_effective"), row.get("eukcc_contamination"),
        _cmp(row.get("euk_qc_duplication_effective"), row.get("eukcc_contamination"), TOLERANCE["contamination"]),
        "euk_qc effective duplication vs EukCC contamination")
    add("completeness (EukCC)", row.get("euk_qc_completeness"), row.get("eukcc_completeness"),
        _cmp(row.get("euk_qc_completeness"), row.get("eukcc_completeness"), TOLERANCE["completeness"]),
        "EukCC grades with its own marker set, so a gap here alone is not a failure")
    add("prokaryote share (Tiara)", row.get("euk_qc_prokaryote_pct"), row.get("tiara_prokarya_pct"),
        _cmp(row.get("euk_qc_prokaryote_pct"), row.get("tiara_prokarya_pct"), TOLERANCE["prokaryote_bp"]),
        "% of bin bp euk_qc removed as prokaryote vs % Tiara labels prokaryote")
    t_ours, t_ind = row.get("euk_qc_tier"), row.get("independent_tier")
    note = "independent tier: compleasm completeness and EukCC contamination on euk_qc's HQ/MQ lines, no rRNA rule"
    if not t_ours or t_ours == "unscored" or not t_ind:
        res = MISSING
    elif t_ours == t_ind:
        res = AGREE
    elif t_ours == "MQ" and t_ind == "HQ" and independent_tier(
            row.get("euk_qc_completeness"), row.get("euk_qc_duplication_effective")) == "HQ":
        # euk_qc's own numbers pass HQ; it says MQ only for want of a nuclear rRNA
        res = AGREE
        note = "euk_qc's numbers pass HQ; MQ only because it found no nuclear 18S/28S"
    else:
        res = DISAGREE
    add("tier", t_ours, t_ind, res, note)
    nb = row.get("euk_qc_nuclear_bp")
    add("nuclear size, Mb", round(nb / 1e6, 2) if nb else None, round(row["bp"] / 1e6, 2) if row.get("bp") else None, INFO,
        "euk_qc nuclear bp after cleaning vs the bin's total bp")
    return out


def pick_target(rows: list[dict]) -> dict | None:
    """The bin that is the control's alga: the same species as a reference, most of the reference covered."""
    cands = [r for r in rows if r.get("species_call") == "same_species"]
    if not cands:
        cands = [r for r in rows if r.get("af_ref") is not None]
    return max(cands, key=lambda r: (r.get("af_ref") or 0)) if cands else None


# --------------------------------------------------------------------------- output

def write_tsv(path: Path, rows: list[dict]) -> None:
    cols: list[str] = []
    for r in rows:
        cols += [k for k in r if k not in cols]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: "" if v is None else v for k, v in r.items()})


def _fmt(v) -> str:
    if v is None or v == "":
        return "–"
    if isinstance(v, float):
        return f"{v:.2f}".rstrip("0").rstrip(".")
    return str(v)


def report_md(ref_rows: list[dict], bin_rows: list[dict], check_rows: list[dict], targets: dict[str, str],
              notes: list[str] | None = None) -> str:
    lines = ["# Control cross-check (Linux, independent tools)", ""]
    for n in notes or []:
        lines += [f"> **Note:** {n}", ""]
    if ref_rows:
        lines += ["## Published reference genomes", "",
                  "What each tool gives a finished genome: the ceiling a perfect bin could reach.", "",
                  "| Control | Reference | Organism | Level | Mb | GC % | compleasm eukaryota C / D | compleasm clade set C / D | EukCC compl. / contam. | Tiara euk / organelle / prok / unknown % |",
                  "|---|---|---|---|---|---|---|---|---|---|"]
        for r in ref_rows:
            lines.append(f"| {r['job']} | {r['accession']} | {r['organism']} | {r['level']} | {r['bp'] / 1e6:.1f} | {_fmt(r['gc'])} | "
                         f"{_fmt(r.get('eukaryota_C'))} / {_fmt(r.get('eukaryota_D'))} | {r.get('clade', '')}: {_fmt(r.get('clade_C'))} / {_fmt(r.get('clade_D'))} | "
                         f"{_fmt(r.get('eukcc_completeness'))} / {_fmt(r.get('eukcc_contamination'))} | "
                         f"{_fmt(r.get('tiara_eukarya_pct'))} / {_fmt(r.get('tiara_organelle_pct'))} / {_fmt(r.get('tiara_prokarya_pct'))} / {_fmt(r.get('tiara_unknown_pct'))} |")
        lines.append("")
    if bin_rows:
        lines += ["## Bins", ""]
        for job, ctrl in CONTROLS.items():
            rows = [r for r in bin_rows if r["job"] == job]
            if not rows:
                continue
            lin = ctrl["grade_lineage"]
            lines += [f"### {job}: {ctrl['organism']}", "",
                      f"| Bin | Mb | Best reference | ANI | AF bin / ref | compleasm {lin} C / D | vs ref % | EukCC compl. / contam. | Tiara prok % | Independent tier | euk_qc tier |",
                      "|---|---|---|---|---|---|---|---|---|---|---|"]
            for r in sorted(rows, key=lambda r: -(r.get("af_ref") or 0)):
                mark = " **(target)**" if targets.get(job) == r["bin"] else ""
                lines.append(f"| {r['bin']}{mark} | {r['bp'] / 1e6:.1f} | {r.get('ref_organism') or '–'} | {_fmt(r.get('ani'))} | "
                             f"{_fmt(r.get('af_bin'))} / {_fmt(r.get('af_ref'))} | {_fmt(r.get(f'compleasm_{lin}'))} / {_fmt(r.get(f'compleasm_{lin}_dup'))} | "
                             f"{_fmt(r.get('completeness_vs_ref'))} | {_fmt(r.get('eukcc_completeness'))} / {_fmt(r.get('eukcc_contamination'))} | "
                             f"{_fmt(r.get('tiara_prokarya_pct'))} | {r.get('independent_tier') or '–'} | {r.get('euk_qc_tier') or '–'} |")
            lines.append("")
            tc = [c for c in check_rows if c["job"] == job and c["bin"] == targets.get(job)]
            if tc:
                lines += [f"Checks on the target bin `{targets[job]}`:", "",
                          "| Check | euk_qc | Independent | Result | Note |", "|---|---|---|---|---|"]
                for c in tc:
                    lines.append(f"| {c['check']} | {_fmt(c['euk_qc'])} | {_fmt(c['independent'])} | {c['result']} | {c['note']} |")
                lines.append("")
    if check_rows:
        bad = [c for c in check_rows if c["result"] == DISAGREE and targets.get(c["job"]) == c["bin"]]
        lines += ["## Verdict", ""]
        if bad:
            lines += [f"**{len(bad)} disagreement(s)** between euk_qc and the independent tools on the target bins:", ""]
            lines += [f"- {c['job']} `{c['bin'] or '-'}`: {c['check']}: euk_qc {_fmt(c['euk_qc'])}, independent {_fmt(c['independent'])}"
                      for c in bad]
        else:
            lines.append("No disagreement between euk_qc and the independent tools on the target bins "
                         "(NEAR and MISSING rows are listed above).")
        lines.append("")
    return "\n".join(lines)
