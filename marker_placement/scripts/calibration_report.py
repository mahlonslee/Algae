"""Write a Markdown summary of one or more calibration_<marker>.json files.

    python scripts/calibration_report.py calibration/calibration_18S.json calibration/calibration_16S_plastid.json
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

RANKS = ("species", "genus", "family", "order", "class")
NICE = {"18S": "Nuclear 18S", "16S_plastid": "Plastid 16S", "rbcL": "rbcL"}


def pct(x):
    return "n/a" if x is None else f"{100 * x:.0f}%"


def report(path: Path) -> str:
    d = json.loads(path.read_text(encoding="utf-8"))
    m = d["marker"]
    out = [f"## {NICE.get(m, m)}", ""]
    out.append(f"{d['n_queries']} query species, {d['n_trials']} leave-out tests. "
               "Query species per lineage: "
               + ", ".join(f"{g.replace('_', ' ')} {n}" for g, n in d["queries_per_group"].items()) + ".")
    out += ["", "### Thresholds (percent identity to the closest reference)", ""]
    out.append("| Set | " + " | ".join(RANKS) + " |")
    out.append("|---|" + "---|" * len(RANKS))
    out.append("| Rule of thumb (before) | " + " | ".join(f"{d['old_thresholds'][r]}" for r in RANKS) + " |")
    out.append("| **Calibrated, all lineages** | " + " | ".join(f"**{d['thresholds'][r]}**" for r in RANKS) + " |")
    for g, th in d["thresholds_by_group"].items():
        out.append(f"| {g.replace('_', ' ')} | " + " | ".join(f"{th[r]}" for r in RANKS) + " |")
    oth = d.get("other_objective_thresholds")
    if oth:
        out.append(f"| *{oth['objective']} objective, all lineages* | " + " | ".join(f"*{oth[r]}*" for r in RANKS) + " |")
    cv = d["cross_validated"]
    out += ["", "### Held-out accuracy (two-fold, split by genus)", ""]
    other = d.get("other_objective_thresholds", {}).get("objective")
    cols = ["old", "pooled", "by_group"] + ([f"{other}_by_group"] if other else [])
    heads = ["Rule of thumb", "Calibrated, all lineages", "Calibrated, per lineage"] + ([f"Per lineage, {other} objective"] if other else [])
    out.append(f"Objective: **{d.get('objective', 'balanced')}**"
               + (f" (keep {d['keep']:.0%} of tests whose closest relative shares exactly that rank above its cut-off)" if d.get("objective") == "conservative" else "")
               + ".")
    out.append("")
    out.append("| Measure | " + " | ".join(heads) + " |")
    out.append("|---|" + "---|" * len(heads))
    rows = [
        ("Exact novelty call", "exact_call_accuracy"),
        ("Call within one step", "within_one_step"),
        ("Call two or more steps too novel", "two_or_more_steps_too_novel"),
        ("Congener present, but called new genus or deeper", "false_new_genus_rate"),
        ("No congener left, but called known or new species", "missed_new_genus_rate"),
        ("New-genus-or-deeper calls that are right", "new_genus_claim_precision"),
    ]
    for label, key in rows:
        out.append(f"| {label} | " + " | ".join(pct(cv[k]["overall"].get(key)) for k in cols) + " |")
    out += ["", "Balanced accuracy of each rank cut-off on its own (held out):", ""]
    out.append("| Rank | " + " | ".join(heads) + " |")
    out.append("|---|" + "---|" * len(heads))
    for r in RANKS:
        out.append(f"| {r} | " + " | ".join(pct(cv[k]["ranks"][r]["balanced_accuracy"]) for k in cols) + " |")
    out += ["", "### Per lineage, held out, with per-lineage thresholds", "",
            "Lineages without a row of their own in the threshold table use the all-lineage values.", ""]
    out.append("| Lineage | Exact call | Within one step | False new genus | Missed new genus |")
    out.append("|---|---|---|---|---|")
    for g, s in cv["by_group"]["groups"].items():
        out.append(f"| {g.replace('_', ' ')} | {pct(s['exact_call_accuracy'])} | {pct(s['within_one_step'])} | "
                   f"{pct(s['false_new_genus_rate'])} | {pct(s['missed_new_genus_rate'])} |")
    ident = d.get("identity_by_truth_rank", {}).get("all", {})
    if ident:
        out += ["", "### Identity to the closest remaining reference, by what it shares with the query", ""]
        out.append("| Closest remaining reference shares | Tests | 5th percentile | Median | 95th percentile |")
        out.append("|---|---|---|---|---|")
        order = ("species", "genus", "family", "order", "class", "subdivision", "division", "supergroup", "domain")
        for r in order:
            if r in ident:
                v = ident[r]
                out.append(f"| {r} | {v['n']} | {v['p05']:.1f} | {v['median']:.1f} | {v['p95']:.1f} |")
    return "\n".join(out) + "\n"


def main(argv: list[str]) -> int:
    print("\n".join(report(Path(p)) for p in argv))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
