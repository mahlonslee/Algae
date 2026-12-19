"""Paired rbcL+cox1 audit (review round 7, development data).
Config 'capped' reproduces v1.1b (cap 6 per species, cached BLAST in work_b) and audits each hidden-species error.
Config 'uncapped' uses every diatom record, so every species with a strain carrying both markers is eligible.
Nested species-split 5-fold threshold choice as in v1.1b. Limitation: one strain per species is scored (strains[s][0]), so a species is judged on a single paired isolate. Outputs: refs/calibration_v1_1/paired_audit/.
"""
import collections, csv, hashlib, os, random, subprocess, sys
sys.argv = [sys.argv[0]]
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "calibrate_v1.py"), encoding="utf-8").read()
exec(compile(src.split("# ------------------------------------------------------------------ main loop")[0], "calibrate_v1_prep", "exec"))
OUT = os.path.join(D, "refs", "calibration_v1_1", "paired_audit"); os.makedirs(OUT, exist_ok=True)
byid = {r["id"]: r for r in recs}
GRID = [x / 2 for x in range(160, 201)]


def search(rs, work, tag):
    os.makedirs(work, exist_ok=True)
    idx = {}; text = []
    for k, r in enumerate(rs): idx[f"s{k}"] = r; text.append(f">s{k}\n{r['seq']}\n")
    text = "".join(text); tag = tag + "_" + hashlib.sha256(text.encode()).hexdigest()[:8]  # same naming as calibrate_v1_1b, so its cache is reused
    fa = os.path.join(work, tag + ".fna")
    with open(fa, "w") as f: f.write(text)
    out = os.path.join(work, tag + ".tsv")
    if not os.path.exists(out):
        subprocess.run([os.path.join(BIN, "makeblastdb.exe"), "-in", fa, "-dbtype", "nucl", "-out", fa + ".db"], check=True, capture_output=True)
        subprocess.run([os.path.join(BIN, "blastn.exe"), "-task", "megablast", "-query", fa, "-db", fa + ".db", "-num_threads", THREADS,
                        "-max_target_seqs", "500", "-evalue", "1e-10", "-dust", "no",
                        "-outfmt", "6 qseqid sseqid length qlen slen nident mismatch gaps", "-out", out], check=True, capture_output=True)
    hits = collections.defaultdict(dict)
    for line in open(out):
        q, s, L, ql, sl, nid, mm, gp = line.split("\t")
        if q == s: continue
        if int(L) / min(int(ql), int(sl)) < MIN_COV: continue
        pid = 100.0 * int(nid) / int(L)
        # one HSP per subject: the longest, ties by identity (max identity alone favours short exact fragments)
        if s not in hits[q] or (int(L), pid) > (hits[q][s][1], hits[q][s][0]): hits[q][s] = (pid, int(L))
    return {idx[q]["id"]: {idx[s]["id"]: v for s, v in d.items()} for q, d in hits.items()}


def ranked(q, hits, hide):
    """best identity per named species (excluding same strain, hidden species), sorted desc"""
    best = {}
    for sid, (pid, L) in hits.get(q["id"], {}).items():
        s = byid[sid]
        if s["unresolved"] or (hide and s["species"] == hide): continue
        if s["species"] == q["species"] and not (s["strain"] and q["strain"] and s["strain"] != q["strain"]): continue
        if s["species"] not in best or pid > best[s["species"]][0]: best[s["species"]] = (pid, L, sid)
    return sorted(best.items(), key=lambda kv: -kv[1][0])


def run(config, sub_by_marker, H):
    pairs = collections.defaultdict(dict)
    for m in ("rbcL", "cox1"):
        for r in sub_by_marker[m]:
            if r["strain"] and not r["unresolved"]: pairs[(r["species"], r["strain"])].setdefault(m, r)
    both = {k: v for k, v in pairs.items() if len(v) == 2}
    strains = collections.defaultdict(list)
    for k in sorted(both): strains[k[0]].append(both[k])
    species = sorted(strains); random.Random(11).shuffle(species)
    folds = [species[i::5] for i in range(5)]
    cache = {}

    def look(q, hide):
        key = (q["rbcL"]["id"], q["cox1"]["id"], hide)
        if key not in cache: cache[key] = (ranked(q["rbcL"], H["rbcL"], hide), ranked(q["cox1"], H["cox1"], hide))
        return cache[key]

    def call(q, hide, tr, tc):
        a, b = look(q, hide)
        if a and b and a[0][0] == b[0][0] and a[0][1][0] >= tr and b[0][1][0] >= tc: return a[0][0]
        return None

    def score(sps, tr, tc, mode):
        c = collections.Counter()
        for s in sps:
            if mode == "present" and len(strains[s]) < 2: continue
            q = strains[s][0]; x = call(q, s if mode == "hidden" else None, tr, tc)
            c["n"] += 1; c["abstain" if x is None else ("correct" if x == s else "wrong")] += 1
        return c

    agg = {m: collections.Counter() for m in ("hidden", "present")}; thr = []; fails = []
    for k in range(5):
        test = folds[k]; train = [s for s in species if s not in test]; best = None
        for tr in GRID:
            for tc in GRID:
                c = score(train, tr, tc, "hidden")
                if c["n"] and c["wrong"] / c["n"] <= 0.05:
                    p = score(train, tr, tc, "present"); cov = (p["correct"] + p["wrong"]) / p["n"] if p["n"] else 0
                    if best is None or cov > best[0]: best = (cov, tr, tc)
        tr, tc = (best[1], best[2]) if best else (100.01, 100.01)
        thr.append(dict(config=config, fold=k, n_train=len(train), t_rbcL=tr, t_cox1=tc))
        for m in agg: agg[m] += score(test, tr, tc, m)
        for s in test:
            q = strains[s][0]; x = call(q, s, tr, tc)
            if x is None or x == s: continue
            a, b = look(q, s)
            top_a = a[0][1][0]; top_b = b[0][1][0]
            fails.append(dict(config=config, fold=k, query_species=sci.get(s, s), query_genus=q["rbcL"]["genus_name"],
                              assigned_species=sci.get(x, x), assigned_genus=byid[a[0][1][2]]["genus_name"],
                              same_genus=q["rbcL"]["genus_name"] == byid[a[0][1][2]]["genus_name"],
                              rbcL_record=q["rbcL"]["acc"], cox1_record=q["cox1"]["acc"], strain_key=q["rbcL"]["strain"],
                              same_isolate_by_strain_key=q["rbcL"]["strain"] == q["cox1"]["strain"],
                              rbcL_pid=round(top_a, 2), rbcL_aln=a[0][1][1], cox1_pid=round(top_b, 2), cox1_aln=b[0][1][1],
                              rbcL_tied_species=sum(1 for _, v in a if v[0] == top_a), cox1_tied_species=sum(1 for _, v in b if v[0] == top_b),
                              rbcL_margin=round(top_a - a[1][1][0], 2) if len(a) > 1 else "", cox1_margin=round(top_b - b[1][1][0], 2) if len(b) > 1 else "",
                              t_rbcL=tr, t_cox1=tc, synonym_check="names differ in NCBI taxonomy (separate taxids)"))
    res = []
    for m, c in agg.items():
        named = c["correct"] + c["wrong"]; n = c["n"]; w = c["wrong"]
        # exact one-sided 95% upper bound (Clopper-Pearson) on error rate among tests
        hi = upper_cp(w, n) if n else ""
        res.append(dict(config=config, test="T2_species_hidden" if m == "hidden" else "T1_species_present", n_species=n,
                        correct=c["correct"], wrong=w, abstain=c["abstain"], coverage=round(named / n, 3) if n else "",
                        precision=round(c["correct"] / named, 3) if named else "", error_rate=round(w / n, 4) if n else "",
                        error_upper95_one_sided=hi,
                        precision_err_upper95=upper_cp(w, named) if named else ""))
    return res, thr, fails, len(species)


def upper_cp(k, n, alpha=0.05):
    """one-sided Clopper-Pearson upper bound by bisection on the binomial CDF"""
    from math import comb
    if k >= n: return 1.0
    lo, hi = k / n, 1.0
    for _ in range(60):
        p = (lo + hi) / 2
        cdf = sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k + 1))
        if cdf > alpha: lo = p
        else: hi = p
    return round(hi, 4)


allres, allthr, allfails, notes = [], [], [], []
dia = {m: [r for r in recs if r["group"] == "Bacillariophyta" and r["marker"] == m] for m in ("rbcL", "cox1")}
capped = {m: subsample(dia[m]) for m in dia}
Hc = {m: search(capped[m], os.path.join(D, "refs", "calibration_v1_1", "work_b"), f"Bacillariophyta_{m}") for m in dia}
Hu = {m: search(dia[m], os.path.join(OUT, "work"), f"uncapped_{m}") for m in dia}
for cfg, subs, H in (("capped_v1_1b", capped, Hc), ("uncapped", dia, Hu)):
    r, t, f, n = run(cfg, subs, H); allres += r; allthr += t; allfails += f; notes.append(f"{cfg}: {n} paired species")
    print(cfg, n, r, file=sys.stderr, flush=True)


def write(name, rows):
    if not rows: open(os.path.join(OUT, name), "w").close(); return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t", restval=""); w.writeheader(); w.writerows(rows)


write("results.tsv", allres); write("thresholds_by_fold.tsv", allthr); write("failures_audit.tsv", allfails)
print("\n".join(notes), file=sys.stderr); print("done", file=sys.stderr)
