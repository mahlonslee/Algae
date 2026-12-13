"""Pass or fail for the package 4 test runs (research/package4-ceiling-plan.md, "Tests").

Reads what tools/algae/run_tiers.py left behind for each run: the row it appended to
results/solver_changes_log.tsv, and score.json and solver.log in work/tiers/<tier>/<label>/.
The labels are the ones run_pc.ps1 uses (see WP4_LABELS there).

    python wp4_check.py --repo "C:/LLM Projects/Algae_ID/mag-research" --out wp4_results.md
    python wp4_check.py --repo ... --h1 200 --out wp4_h1.md

    python wp4_check.py --repo ... --only S --out wp4_S.md       # the switch-off checks alone

Writes a Markdown table of every check and wp4_choice.json next to --out:
{"value": 150 or 200, "exit_pass": true/false, ...}. Exit code 0 when the exit test passes
(or, with --h1 or --only S, when those pass), 1 when it does not, 2 when a run it needs is
missing, 3 on an error in this script. Bin sizes are the summed sequence lengths of the bin's
FASTA in kept_bins/. Rows logged from a dirty tree (+dirty) count as missing. Standard library only.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
from pathlib import Path

MB = 1e6
BIG = 45 * MB                    # "no bin over 45 Mb"
TOL = 0.5                        # "unchanged": within 0.5 points of completeness and purity
NEW_TESTS = ("test_euk_ceiling_gate", "test_bin_ceiling_and_soup_trigger",
             "test_soup_trigger_follows_ceiling", "test_euk_ceiling_parity")


class Missing(Exception):
    pass


class Runs:
    def __init__(self, repo: Path, work: Path):
        self.work = work
        self.rows = {}
        log = repo / "results" / "solver_changes_log.tsv"
        if log.exists():
            with open(log, encoding="utf-8", newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    label = (r.get("change") or "").split(" ")[0]
                    dirty = (r.get("commit") or "").endswith("+dirty")
                    self.rows[(label, r.get("tier"))] = None if dirty else (r.get("result") or "")   # latest wins
        self.cache = {}

    def result(self, label, tier):
        if (label, tier) not in self.rows:
            raise Missing(f"{tier} {label}: no row in solver_changes_log.tsv")
        if self.rows[(label, tier)] is None:
            raise Missing(f"{tier} {label}: the latest row was run from a tree with uncommitted changes (+dirty)")
        return self.rows[(label, tier)]

    def score(self, label, tier):
        if (label, tier) not in self.cache:
            self.cache[(label, tier)] = self._score(label, tier)
        return self.cache[(label, tier)]

    def _score(self, label, tier):
        p = self.work / tier / label / "score.json"
        if not p.exists():
            raise Missing(f"{tier} {label}: {p} missing")
        sc = json.loads(p.read_text(encoding="utf-8"))
        kept = self.work / tier / label / "kept_bins"
        for b in sc["bins"]:          # ref_score's bp is a 31-mer count; use the real length where the FASTA is there
            b["kmers"] = b["bp"]
            f = kept / (b["bin"] + ".fa")
            if f.exists():
                b["bp"] = fasta_len(f)
        lens = {b["bin"]: b["bp"] for b in sc["bins"]}
        for v in sc["refs"].values():
            v["bp"] = lens.get(v["best_bin"], v["bp"])
        return sc

    def log(self, label, tier):
        p = self.work / tier / label / "solver.log"
        return p.read_text(encoding="utf-8", errors="replace") if p.exists() else ""

    def sha(self, label, tier):
        m = re.search(r"bins_sha=(\w+)", self.result(label, tier))
        return m.group(1) if m else None

    def solver(self, label, tier):
        """-> (seconds, GB) of the solver run."""
        m = re.search(r"solver=([\d.]+)s/([\d.]+)GB", self.result(label, tier))
        return (float(m.group(1)), float(m.group(2))) if m else (None, None)

    def asm_gb(self, label, tier):
        m = re.search(r"asm=[^/;]*/([\d.]+)GB", self.result(label, tier))
        return float(m.group(1)) if m else None


def fasta_len(path):
    n = 0
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rb") as fh:
        for line in fh:
            if not line.startswith(b">"):
                n += len(line.strip())
    return n


def ref_sum(d, name):
    """A reference's share, adding its organelle parts (name.cp, name.mt)."""
    return sum(v for k, v in d.items() if k == name or k.startswith(name + "."))


def big_bins(score):
    return [b for b in score["bins"] if b["bp"] > BIG]


def unchanged(runs, label, base, tier, refs=None):
    """Each nuclear reference's best bin (or only those in refs) within TOL of the baseline. -> (ok, note)."""
    a, b = runs.score(label, tier)["refs"], runs.score(base, tier)["refs"]
    bad = []
    for k, v in b.items():
        if "." in k or k not in a or (refs and k not in refs):
            continue
        dc, dp = a[k]["completeness"] - v["completeness"], a[k]["purity"] - v["purity"]
        if abs(dc) > TOL or abs(dp) > TOL:
            bad.append(f"{k} {a[k]['completeness']:.2f}/{a[k]['purity']:.2f} vs {v['completeness']:.2f}/{v['purity']:.2f}")
    return not bad, "; ".join(bad) or "within 0.5"


def ceiling_lines(text):
    """[ceiling] ns1bin0000: 101.0 Mb, ceiling 150 Mb, 63 eukaryote markers, duplication 0.012, confirmed=True"""
    out = {}
    for m in re.finditer(r"^\[ceiling\] (\S+): ([\d.]+) Mb, ceiling (\d+) Mb, (\d+) eukaryote markers, "
                         r"duplication ([\d.]+), confirmed=(\w+)", text, re.M):
        out[m.group(1)] = {"mb": float(m.group(2)), "ceiling": int(m.group(3)), "present": int(m.group(4)),
                           "dup": float(m.group(5)), "confirmed": m.group(6) == "True"}
    return out


class Report:
    def __init__(self):
        self.rows = []

    def add(self, test, setting, ok, note):
        self.rows.append((test, setting, "PASS" if ok is True else "FAIL" if ok is False else "RECORD", note))
        return ok

    def passed(self, test, setting=None):
        rows = [r for r in self.rows if r[0] == test and (setting is None or r[1] in (setting, "-"))]
        return bool(rows) and all(r[2] != "FAIL" for r in rows)

    def md(self):
        lines = ["| Test | Setting | Result | Detail |", "|---|---|---|---|"]
        lines += [f"| {t} | {s} | {r} | {n} |" for t, s, r, n in self.rows]
        return "\n".join(lines)


def safe(rep, test, setting, fn):
    try:
        fn()
    except Missing as e:
        rep.add(test, setting, False, f"missing run: {e}")
    except Exception as e:          # a run with odd output must show as a failed check, not crash the script
        rep.add(test, setting, False, f"could not evaluate: {type(e).__name__}: {e}")


def check_all(runs, unit_base, unit_new, values=(150, 200), only_s=False):
    rep = Report()

    def s1():
        for t in ("T6", "T6s"):
            a, b = runs.sha("wp4_S1_off", t), runs.sha("wp4_base_off", t)
            rep.add("S1", "-", a == b and a is not None, f"{t} bins_sha {a} vs baseline {b}")

    def s2():
        for t in ("T1", "T2", "T3a", "T3b", "T3s", "T5"):
            a, b = runs.sha("wp4_S2", t), runs.sha("wp4_base_algae45", t)
            rep.add("S2", "-", a == b and a is not None, f"{t} bins_sha {a} vs package 3 at 45 Mb {b}")

    def s3():
        for t in ("T1", "T3a", "T4"):
            a, b = runs.sha("wp4_S3_py", t), runs.sha("wp4_pos150", t)
            rep.add("S3", "-", a == b and a is not None, f"{t} Python {a} vs Rust {b}")

    def s4():
        if not (unit_base and unit_new and unit_base.exists() and unit_new.exists()):
            raise Missing("unit test results (wp4_unit_base.txt / wp4_unit_new.txt)")
        base, new = read_units(unit_base), read_units(unit_new)
        lost = sorted(k for k, v in base.items() if v == "PASS" and new.get(k) != "PASS")
        newfail = sorted(k for k, v in new.items() if v != "PASS" and base.get(k) == "PASS")
        missing_new = [t for t in NEW_TESTS if not any(k.endswith("::" + t) and v == "PASS" for k, v in new.items())]
        nb = sum(v == "PASS" for v in base.values())
        nn = sum(v == "PASS" for v in new.values())
        ok = not lost and not newfail and not missing_new
        rep.add("S4", "-", ok, f"{nn} pass now, {nb} before; lost {lost or 'none'}; new tests not passing "
                               f"{missing_new or 'none'}")

    for name, fn in (("S1", s1), ("S2", s2), ("S3", s3), ("S4", s4)):
        if only_s and name == "S3":
            continue                # S3 compares with the 150 Mb runs, which come later
        safe(rep, name, "-", fn)
    if only_s:
        ok = all(rep.passed(t) for t in ("S1", "S2", "S4"))
        return rep, {"s_pass": ok}

    for v in (45, 80) + tuple(values):
        lab = f"wp4_pos{v}"

        def p1(v=v, lab=lab):
            sc = runs.score(lab, "T4")["refs"]["creinh"]
            ce = ceiling_lines(runs.log(lab, "T4")).get(sc["best_bin"])
            note = (f"best bin {sc['best_bin']} {sc['bp'] / MB:.1f} Mb, {sc['completeness']:.2f}% complete, "
                    f"{sc['purity']:.2f}% pure, confirmed={ce['confirmed'] if ce else 'no [ceiling] line'}")
            if v in (45, 80):
                return rep.add("P1", f"{v} Mb", None, note)
            t_new, _ = runs.solver(lab, "T4")
            t_base, _ = runs.solver("wp4_base_algae", "T4")
            if t_new is None or not t_base:
                raise Missing(f"T4 {lab}: no solver time in the log row")
            ok = sc["completeness"] >= 85 and sc["purity"] >= 97 and bool(ce and ce["confirmed"]) and t_new <= 1.10 * t_base
            rep.add("P1", f"{v} Mb", ok, note + f"; solver {t_new:.0f}s vs package 3 {t_base:.0f}s (limit +10%)")

        def p2(v=v, lab=lab):
            sc = runs.score(lab, "T5")
            plant = [f"{b['bin']} {b['bp'] / MB:.0f} Mb {ref_sum(b['of_bin'], 'athal'):.1f}% plant"
                     for b in big_bins(sc) if ref_sum(b["of_bin"], "athal") > 5]
            ok_t, note_t = unchanged(runs, lab, "wp4_base_algae", "T5", refs=("tauri",))
            rep.add("P2", f"{v} Mb", not plant and ok_t,
                    f"big bins with >5% plant: {plant or 'none'}; O. tauri bin {note_t}")

        safe(rep, "P1", f"{v} Mb", p1)
        safe(rep, "P2", f"{v} Mb", p2)
        if v in (45, 80):
            continue

        def p3(v=v, lab=lab):
            sc = runs.score(lab, "T5e")
            both = [b["bin"] for b in sc["bins"]
                    if ref_sum(b["recovered"], "tauri") > 5 and ref_sum(b["recovered"], "athal") > 5]
            ok_t, note_t = unchanged(runs, lab, "wp4_base_algae", "T5e", refs=("tauri",))
            ce = ceiling_lines(runs.log(lab, "T5e"))
            if not sc["bins"]:
                return rep.add("P3", f"{v} Mb", False, "T5e produced no bins")
            ath = max(sc["bins"], key=lambda b: ref_sum(b["recovered"], "athal"))
            dup = ce.get(ath["bin"], {}).get("dup")
            rep.add("P3", f"{v} Mb", not both and ok_t,
                    f"bins holding >5% of both: {both or 'none'}; O. tauri bin {note_t}; largest A. thaliana bin "
                    f"{ath['bin']} {ath['bp'] / MB:.0f} Mb, euk_dup_frac {dup if dup is not None else 'n/a'}")

        def p4(v=v, lab=lab):
            big = [f"{b['bin']} {b['bp'] / MB:.0f} Mb" for b in big_bins(runs.score(lab, "T9"))]
            rep.add("P4", f"{v} Mb", not big, f"bins over 45 Mb: {big or 'none'}")

        def p5(v=v, lab=lab):
            for t in ("T1", "T2", "T3a", "T3b", "T3s"):
                ok_t, note_t = unchanged(runs, lab, "wp4_base_algae", t)
                big = [b["bin"] for b in big_bins(runs.score(lab, t))]
                rep.add("P5", f"{v} Mb", ok_t and not big, f"{t}: {note_t}; bins over 45 Mb {big or 'none'}")

        def m1(v=v, lab=lab):
            asm = runs.asm_gb(lab, "T4d")
            tsec, sgb = runs.solver(lab, "T4d")
            if asm is None or sgb is None:
                raise Missing(f"T4d {lab}: no memory figures in the log row")
            peak = max(asm, sgb)
            sc = runs.score(lab, "T4d")["refs"]["creinh"]
            ce = ceiling_lines(runs.log(lab, "T4d")).get(sc["best_bin"])
            ok = peak < 46 and sc["completeness"] >= 85 and sc["purity"] >= 97 and bool(ce and ce["confirmed"])
            rep.add("M1", f"{v} Mb", ok, f"peak {peak:.1f} GB (assembly {asm} GB; solver Python {sgb} GB, its bm-scg "
                                         f"child not counted); solver {tsec:.0f}s; C. reinhardtii {sc['completeness']:.2f}% / "
                                         f"{sc['purity']:.2f}% in {sc['best_bin']}, confirmed={ce['confirmed'] if ce else 'no'}")

        def m2(v=v, lab=lab):
            _, new = runs.solver(lab, "T4")
            _, base = runs.solver("wp4_base_algae", "T4")
            rep.add("M2", f"{v} Mb", new is not None and base is not None and new <= base + 1.0,
                    f"solver peak {new} GB vs package 3 {base} GB (limit +1 GB)")

        for name, fn in (("P3", p3), ("P4", p4), ("P5", p5), ("M1", m1), ("M2", m2)):
            safe(rep, name, f"{v} Mb", fn)

    def p4_blunt():
        sc = runs.score("wp4_base_algae", "T9")
        if not sc["bins"]:
            raise Missing("T9 wp4_base_algae: no bins")
        b = max(sc["bins"], key=lambda x: x["bp"])
        mixed = [k for k, x in b["recovered"].items() if x > 5 and "." not in k]
        rep.add("P4", "today's blunt 150 Mb", None, f"largest bin {b['bin']} {b['bp'] / MB:.0f} Mb, mixes {mixed}")

    safe(rep, "P4", "today's blunt 150 Mb", p4_blunt)

    gate200 = all(rep.passed(t, "200 Mb") for t in ("P1", "P2", "P4", "P5", "M1", "M2"))
    value = 200 if gate200 else 150
    fails200 = sorted({r[0] for r in rep.rows if r[1] == "200 Mb" and r[2] == "FAIL"})
    # P2 must pass at every setting up to the chosen value; a P2 failure at 200 alone falls back to 150
    # instead of failing the exit test.
    p2_ok = all(rep.passed("P2", f"{v} Mb") for v in (45, 80) + tuple(x for x in values if x <= value))
    exit_ok = (all(rep.passed(t) for t in ("S1", "S2", "S3", "S4")) and p2_ok
               and all(rep.passed(t, f"{value} Mb") for t in ("P1", "P3", "P4", "P5", "M1", "M2")))
    return rep, {"value": value, "exit_pass": exit_ok, "failed_at_200": fails200}


def read_units(path):
    out = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.split("\t")
        if len(parts) >= 2:
            out[parts[0]] = parts[1]
    return out


def check_h1(runs, value):
    rep = Report()

    def h1():
        ok, note = unchanged(runs, f"wp4_h1_{value}", "wp4_base_algae", "T7")
        rep.add("H1", f"{value} Mb", ok, f"T7 diatom {note}")

    safe(rep, "H1", f"{value} Mb", h1)
    return rep, {"value": value, "h1_pass": rep.passed("H1")}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--repo", type=Path, required=True, help="the mag-research folder")
    ap.add_argument("--work", type=Path, help="tier work folder (default: <repo>/../work/tiers)")
    ap.add_argument("--unit-base", type=Path, help="unit test results before the patch")
    ap.add_argument("--unit-new", type=Path, help="unit test results after the patch")
    ap.add_argument("--h1", type=int, choices=[150, 200], help="check H1 at this value only")
    ap.add_argument("--only", choices=["S"], help="S: only the switch-off checks S1, S2 and S4")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    name = "wp4_h1.json" if a.h1 else "wp4_S.json" if a.only else "wp4_choice.json"
    a.out.parent.mkdir(parents=True, exist_ok=True)
    (a.out.parent / name).unlink(missing_ok=True)       # never leave an old verdict behind
    try:
        runs = Runs(a.repo, a.work or a.repo.parent / "work" / "tiers")
        if a.h1:
            rep, verdict = check_h1(runs, a.h1)
            ok = verdict["h1_pass"]
            head = f"# Package 4 H1\n\nH1 at {a.h1} Mb: **{'PASS' if ok else 'FAIL'}**.\n\n"
        elif a.only:
            rep, verdict = check_all(runs, a.unit_base, a.unit_new, only_s=True)
            ok = verdict["s_pass"]
            head = f"# Package 4 switch-off checks\n\nS1, S2, S4: **{'PASS' if ok else 'FAIL'}**.\n\n"
        else:
            rep, verdict = check_all(runs, a.unit_base, a.unit_new)
            ok = verdict["exit_pass"]
            head = ("# Package 4 exit test\n\nChosen value: **" + str(verdict["value"]) + " Mb**"
                    + (f" (200 Mb failed {', '.join(verdict['failed_at_200'])})" if verdict.get("failed_at_200") else "")
                    + f". Exit test: **{'PASS' if ok else 'FAIL'}**.\n\n")
    except Exception as e:
        print(f"wp4_check.py error: {type(e).__name__}: {e}", file=sys.stderr)
        return 3
    a.out.write_text(head + rep.md() + "\n", encoding="utf-8")
    (a.out.parent / name).write_text(json.dumps(verdict, indent=1), encoding="utf-8")
    print(head + rep.md())
    if any("missing run" in r[3] for r in rep.rows):
        return 2
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
