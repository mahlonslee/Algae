"""Calibration v1.1b (review round 6): exact-match rescoring, top-100 saturation, and a jointly tuned
rbcL+cox1 agreement rule on all diatom species with a strain carrying both markers (nested, species-split).
Reuses v1's data preparation. Outputs go to refs/calibration_v1_1 with a v1_1b_ prefix.
"""
import collections, csv, hashlib, math, os, random, subprocess, sys
sys.argv = [sys.argv[0]]
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "calibrate_v1.py"), encoding="utf-8").read()
exec(compile(src.split("# ------------------------------------------------------------------ main loop")[0], "calibrate_v1_prep", "exec"))
OUT = os.path.join(D, "refs", "calibration_v1_1"); WORK = os.path.join(OUT, "work_b"); os.makedirs(WORK, exist_ok=True)
byid = {r["id"]: r for r in recs}
MAXT = "500"


def wilson(k, n, z=1.96):
    if n == 0: return ("", "")
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (round(max(0, (c - h) / d), 4), round((c + h) / d, 4))


def search(rs, tag):
    """all-vs-all megablast; returns {qid: {sid: (pid, exact, cov)}}, plus raw hit counts per query"""
    idx = {}; text = []
    for k, r in enumerate(rs): idx[f"s{k}"] = r; text.append(f">s{k}\n{r['seq']}\n")
    text = "".join(text); tag = tag + "_" + hashlib.sha256(text.encode()).hexdigest()[:8]  # cache name follows the FASTA content
    fa = os.path.join(WORK, tag + ".fna")
    with open(fa, "w") as f: f.write(text)
    out = os.path.join(WORK, tag + ".tsv")
    if not os.path.exists(out):
        subprocess.run([os.path.join(BIN, "makeblastdb.exe"), "-in", fa, "-dbtype", "nucl", "-out", fa + ".db"], check=True, capture_output=True)
        subprocess.run([os.path.join(BIN, "blastn.exe"), "-task", "megablast", "-query", fa, "-db", fa + ".db", "-num_threads", THREADS,
                        "-max_target_seqs", MAXT, "-evalue", "1e-10", "-dust", "no",
                        "-outfmt", "6 qseqid sseqid length qlen slen nident mismatch gaps", "-out", out], check=True, capture_output=True)
    hits = collections.defaultdict(dict); nraw = collections.defaultdict(set)  # distinct subjects per query, not HSP rows
    for line in open(out):
        q, s, L, ql, sl, nid, mm, gp = line.split("\t")
        nraw[q].add(s)
        if q == s: continue
        cov = int(L) / min(int(ql), int(sl))
        if cov < MIN_COV: continue
        pid = 100.0 * int(nid) / int(L); exact = int(mm) == 0 and int(gp) == 0
        # one HSP per subject: the longest (highest coverage), ties by identity; max identity alone favours short exact fragments
        if s not in hits[q] or (cov, pid) > (hits[q][s][2], hits[q][s][0]): hits[q][s] = (pid, exact, cov)
    return ({idx[q]["id"]: {idx[s]["id"]: v for s, v in d.items()} for q, d in hits.items()},
            {idx[q]["id"]: len(v) for q, v in nraw.items()})


def best_named(q, hits, hide_species=None):
    b = None
    for sid, (pid, exact, cov) in hits.get(q["id"], {}).items():
        s = byid[sid]
        if s["unresolved"]: continue
        if hide_species and s["species"] == hide_species: continue
        if s["species"] == q["species"] and not (s["strain"] and q["strain"] and s["strain"] != q["strain"]): continue
        if b is None or pid > b[0]: b = (pid, s["species"], exact, cov)
    return b


rows_exact, rows_sat = [], []
H = {}
for grp, marker in (("Bacillariophyta", "rbcL"), ("Bacillariophyta", "cox1"), ("Trebouxiophyceae", "rbcL")):
    sub = subsample([r for r in recs if r["group"] == grp and r["marker"] == marker])
    hits, nraw = search(sub, f"{grp}_{marker}")
    if grp == "Bacillariophyta": H[marker] = (sub, hits)
    per_sp = collections.defaultdict(lambda: [0, False, False])  # best pid, exact (0 mm/0 gap), exact over >=95% of shorter
    sat = collections.Counter()
    for q in sub:
        if q["unresolved"]: continue
        b = best_named(q, hits, hide_species=q["species"])
        if nraw.get(q["id"], 0) >= int(MAXT):
            sat["queries_at_cap"] += 1
            if all(v[1] for v in hits.get(q["id"], {}).values()): sat["at_cap_all_exact"] += 1
        sat["queries"] += 1
        if not b: continue
        e = per_sp[q["species"]]
        e[0] = max(e[0], b[0]); e[1] = e[1] or b[2]; e[2] = e[2] or (b[2] and b[3] >= 0.95)
    n = len(per_sp)
    for lab, k in (("exact_0mm_0gap_region", 1), ("exact_over_ge95pct_of_shorter", 2)):
        x = sum(1 for v in per_sp.values() if v[k]); lo, hi = wilson(x, n)
        rows_exact.append(dict(group=grp, marker=marker, species_with_any_hit=n, criterion=lab, species=x, share=round(x / n, 4), lo95=lo, hi95=hi))
    rows_sat.append(dict(group=grp, marker=marker, max_target_seqs=MAXT, **sat))
    print(grp, marker, rows_exact[-2:], rows_sat[-1], file=sys.stderr, flush=True)

# ---- joint rbcL+cox1 rule, species-split nested folds
pairs = collections.defaultdict(dict)
for marker in ("rbcL", "cox1"):
    for r in H[marker][0]:
        if r["strain"] and not r["unresolved"]: pairs[(r["species"], r["strain"])].setdefault(marker, r)
both = {k: v for k, v in pairs.items() if len(v) == 2}
species = sorted({k[0] for k in both}); random.Random(11).shuffle(species)
strains = collections.defaultdict(list)
for k in both: strains[k[0]].append(both[k])
folds = [species[i::5] for i in range(5)]
GRID = [x / 2 for x in range(160, 201)]  # 80.0 .. 100.0 step 0.5


CACHE = {}


def joint_call(q, hide, tr, tc):
    key = (q["rbcL"]["id"], q["cox1"]["id"], hide)
    if key not in CACHE:
        CACHE[key] = (best_named(q["rbcL"], H["rbcL"][1], hide), best_named(q["cox1"], H["cox1"][1], hide))
    a, b = CACHE[key]
    if a and b and a[1] == b[1] and a[0] >= tr and b[0] >= tc: return a[1]
    return None


def score(sps, tr, tc, mode):
    c = collections.Counter()
    for s in sps:
        if mode == "present" and len(strains[s]) < 2: continue
        q = strains[s][0]
        call = joint_call(q, s if mode == "hidden_species" else None, tr, tc)
        c["n"] += 1
        c["abstain" if call is None else ("correct" if call == s else "wrong")] += 1
    return c


fold_rows, agg = [], {m: collections.Counter() for m in ("hidden_species", "present")}
for k in range(5):
    test = folds[k]; train = [s for s in species if s not in folds[k]]
    best = None
    for tr in GRID:
        for tc in GRID:
            c = score(train, tr, tc, "hidden_species")
            if c["n"] and c["wrong"] / c["n"] <= 0.05:
                p = score(train, tr, tc, "present"); cov = (p["correct"] + p["wrong"]) / p["n"] if p["n"] else 0
                if best is None or cov > best[0]: best = (cov, tr, tc)
    tr, tc = (best[1], best[2]) if best else (100.01, 100.01)
    fold_rows.append(dict(fold=k, n_train_species=len(train), t_rbcL=tr, t_cox1=tc, train_present_coverage=round(best[0], 3) if best else ""))
    for m in agg: agg[m] += score(test, tr, tc, m)
joint_rows = []
for m, c in agg.items():
    named = c["correct"] + c["wrong"]; lo, hi = wilson(c["wrong"], c["n"])
    joint_rows.append(dict(test=m, n_species=c["n"], correct=c["correct"], wrong=c["wrong"], abstain=c["abstain"],
                           decision_coverage=round(named / c["n"], 3) if c["n"] else "", precision=round(c["correct"] / named, 3) if named else "",
                           wrong_rate=round(c["wrong"] / c["n"], 4) if c["n"] else "", wrong_lo95=lo, wrong_hi95=hi))
print("joint", len(species), "species", fold_rows, joint_rows, file=sys.stderr)


def write(name, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, keys, delimiter="\t", restval=""); w.writeheader(); w.writerows(rows)


write("v1_1b_exact_matches.tsv", rows_exact); write("v1_1b_saturation.tsv", rows_sat)
write("v1_1b_joint_thresholds_by_fold.tsv", fold_rows); write("v1_1b_joint_results.tsv", joint_rows)
print("done", file=sys.stderr)
