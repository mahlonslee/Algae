"""Calibration v1.1: open-set (nearest-neighbour) calibration with nested, species-split validation.

Reuses v1's sequence set and taxonomy (imports calibrate_v1 helpers by running its loading code is avoided:
we re-read v1's work FASTAs is fragile, so this script rebuilds the subsample with the same seed/cap).
Per query: best conspecific other strain (D1), best named heterospecific, best other-genus, best unnamed,
searched across the whole group (megablast, top 100 hits). Decision: call "named species = best named hit's
species" if best named identity >= T; T is chosen on training folds (species-split, 5 folds) as the lowest
value whose false-known rate on training hidden-species queries <= 5%; then evaluated on held-out species.
"""
import collections, csv, gzip, hashlib, math, os, random, re, subprocess, sys
sys.argv = [sys.argv[0]]
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "calibrate_v1.py"), encoding="utf-8").read()
# load v1 data-preparation code only (up to the main loop)
exec(compile(src.split("# ------------------------------------------------------------------ main loop")[0], "calibrate_v1_prep", "exec"))
OUT = os.path.join(D, "refs", "calibration_v1_1"); WORK = os.path.join(OUT, "work"); os.makedirs(WORK, exist_ok=True)
byid = {r["id"]: r for r in recs}
TARGET_FK = 0.05

def wilson(k, n, z=1.96):
    if n == 0: return ("", "")
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (round((c - h) / d, 4), round((c + h) / d, 4))

def search(rs, tag):
    idx = {}; text = []
    for k, r in enumerate(rs): idx[f"s{k}"] = r; text.append(f">s{k}\n{r['seq']}\n")
    text = "".join(text); tag = tag + "_" + hashlib.sha256(text.encode()).hexdigest()[:8]  # cache name follows the FASTA content
    fa = os.path.join(WORK, tag + ".fna")
    with open(fa, "w") as f: f.write(text)
    out = os.path.join(WORK, tag + ".tsv")
    if not os.path.exists(out):
        subprocess.run([os.path.join(BIN, "makeblastdb.exe"), "-in", fa, "-dbtype", "nucl", "-out", fa + ".db"], check=True, capture_output=True)
        subprocess.run([os.path.join(BIN, "blastn.exe"), "-task", "megablast", "-query", fa, "-db", fa + ".db", "-num_threads", THREADS,
                        "-max_target_seqs", "100", "-evalue", "1e-10", "-dust", "no", "-outfmt", "6 qseqid sseqid length qlen slen bitscore nident", "-out", out],
                       check=True, capture_output=True)
    hits = collections.defaultdict(dict)
    for line in open(out):
        q, s, L, ql, sl, bits, nid = line.split("\t")
        if q == s: continue
        cov = int(L) / min(int(ql), int(sl))
        if cov < MIN_COV: continue
        pid = 100.0 * int(nid) / int(L)
        if s not in hits[q] or pid > hits[q][s]: hits[q][s] = pid
    return {idx[q]["id"]: {idx[s]["id"]: v for s, v in d.items()} for q, d in hits.items()}

def nearest(q, hits, exclude_species=None, exclude_genus=None):
    best = dict(con=None, het=None, het_sp=None, gen=None, unn=None)
    for sid, pid in hits.get(q["id"], {}).items():
        s = byid[sid]
        if exclude_species and s["species"] == exclude_species: continue
        if exclude_genus and s["genus"] == exclude_genus: continue
        if s["unresolved"]:
            best["unn"] = max(best["unn"] or 0, pid); continue
        if s["species"] == q["species"]:
            if s["strain"] and q["strain"] and s["strain"] != q["strain"]: best["con"] = max(best["con"] or 0, pid)
            continue
        if best["het"] is None or pid > best["het"]: best["het"], best["het_sp"] = pid, s["species"]
        if s["genus"] != q["genus"]: best["gen"] = max(best["gen"] or 0, pid)
    return best

def best_named(q, hits, exclude_species=None, exclude_genus=None):
    """best resolved hit of any species (incl. conspecific other strains), after exclusions"""
    b = None
    for sid, pid in hits.get(q["id"], {}).items():
        s = byid[sid]
        if s["unresolved"] or sid == q["id"]: continue
        if exclude_species and s["species"] == exclude_species: continue
        if exclude_genus and s["genus"] == exclude_genus: continue
        if s["species"] == q["species"] and not (s["strain"] and q["strain"] and s["strain"] != q["strain"]): continue  # same strain = D0
        if b is None or pid > b[0]: b = (pid, s["species"], s["genus"])
    return b

def evaluate(queries, hits, T, mode):
    """mode present: other strains of own species available; hidden_species / hidden_genus: removed."""
    c = collections.Counter()
    for q in queries:
        ex_s = q["species"] if mode == "hidden_species" else None; ex_g = q["genus"] if mode == "hidden_genus" else None
        b = best_named(q, hits, ex_s, ex_g)
        if b is None or b[0] < T: c["abstain" if mode == "present" else "correct_reject"] += 1
        elif b[1] == q["species"]: c["correct_named"] += 1
        else: c["wrong_named"] += 1
    return c

SETS = [("Bacillariophyta", "rbcL"), ("Bacillariophyta", "cox1"), ("Trebouxiophyceae", "rbcL")]
nn_rows, res_rows, thr_rows = [], [], []
for grp, marker in SETS:
    sub = subsample([r for r in recs if r["group"] == grp and r["marker"] == marker])
    hits = search(sub, f"{grp}_{marker}")
    for q in sub:
        if q["unresolved"]: continue
        b = nearest(q, hits)
        nn_rows.append(dict(group=grp, marker=marker, query=q["id"], species=q["species_name"], genus=q["genus_name"],
                            best_conspecific=b["con"], best_named_heterospecific=b["het"], best_other_genus=b["gen"], best_unnamed=b["unn"]))
    # queries: resolved species with >=2 strains (so 'present' is testable)
    sp_strains = collections.defaultdict(set)
    for r in sub:
        if not r["unresolved"] and r["strain"]: sp_strains[r["species"]].add(r["strain"])
    species = sorted(s for s, v in sp_strains.items() if len(v) >= 2)
    random.Random(7).shuffle(species)
    folds = [species[i::5] for i in range(5)]
    qby = collections.defaultdict(list)
    for r in sub:
        if r["species"] in sp_strains and r["strain"] and not r["unresolved"]: qby[r["species"]].append(r)
    agg = {m: collections.Counter() for m in ("present", "hidden_species", "hidden_genus")}
    for k in range(5):
        test = set(folds[k]); train = [s for s in species if s not in test]
        trq = [qby[s][0] for s in train]
        # choose lowest T with training false-known (hidden species) <= TARGET
        T = 100.01
        for t in [x / 10 for x in range(1000, 799, -1)]:
            c = evaluate(trq, hits, t, "hidden_species"); n = sum(c.values())
            if n and c["wrong_named"] / n <= TARGET_FK: T = t
            else: break
        thr_rows.append(dict(group=grp, marker=marker, fold=k, n_train_species=len(train), threshold=T))
        teq = [qby[s][0] for s in test]
        for m in agg: agg[m] += evaluate(teq, hits, T, m)
    for m, c in agg.items():
        n = sum(c.values()); named = c["correct_named"] + c["wrong_named"]
        row = dict(group=grp, marker=marker, test=m, n_species=n, **{k: c[k] for k in ("correct_named", "wrong_named", "correct_reject", "abstain")},
                   decision_coverage=round(named / n, 3) if n else "", precision=round(c["correct_named"] / named, 3) if named else "")
        if m != "present":
            lo, hi = wilson(c["wrong_named"], n); row.update(false_known_rate=round(c["wrong_named"] / n, 4) if n else "", fk_95lo=lo, fk_95hi=hi)
        res_rows.append(row)
    print(grp, marker, "species tested", len(species), [r for r in res_rows if r["group"] == grp and r["marker"] == marker], file=sys.stderr, flush=True)

# paired rbcL + cox1 (diatoms): strains with both markers, species with >=2 such strains
pair = collections.defaultdict(dict)
for r in recs:
    if r["group"] == "Bacillariophyta" and r["strain"] and not r["unresolved"]: pair[(r["species"], r["strain"])][r["marker"]] = r
both = {k: v for k, v in pair.items() if len(v) == 2}
spc = collections.Counter(k[0] for k in both)
psp = [s for s, n in spc.items() if n >= 2]
H = {}
for marker in ("rbcL", "cox1"):
    rs = [r for r in recs if r["group"] == "Bacillariophyta" and r["marker"] == marker]
    H[marker] = search(rs, f"paired_{marker}_all")
Tm = {m: statistics.median([t["threshold"] for t in thr_rows if t["group"] == "Bacillariophyta" and t["marker"] == m]) for m in ("rbcL", "cox1")}
pc = {k: collections.Counter() for k in ("rbcL", "cox1", "both_agree")}
for s in psp:
    k = next(k for k in both if k[0] == s); q = both[k]
    for mode in ("present", "hidden_species"):
        calls = {}
        for m in ("rbcL", "cox1"):
            b = best_named(q[m], H[m], s if mode == "hidden_species" else None)
            calls[m] = (b[1] if b and b[0] >= Tm[m] else None)
            pc[m][(mode, "abstain" if calls[m] is None else ("correct" if calls[m] == s else "wrong"))] += 1
        agree = calls["rbcL"] if calls["rbcL"] and calls["rbcL"] == calls["cox1"] else None
        pc["both_agree"][(mode, "abstain" if agree is None else ("correct" if agree == s else "wrong"))] += 1
paired_rows = []
for m, c in pc.items():
    for mode in ("present", "hidden_species"):
        n = sum(v for (md, _), v in c.items() if md == mode); w = c[(mode, "wrong")]
        lo, hi = wilson(w, n)
        paired_rows.append(dict(rule=m, test=mode, n_species=n, correct=c[(mode, "correct")], wrong=w, abstain=c[(mode, "abstain")],
                                wrong_rate=round(w / n, 4) if n else "", wrong_95lo=lo, wrong_95hi=hi, threshold_rbcL=Tm["rbcL"], threshold_cox1=Tm["cox1"]))

def write(name, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    op = gzip.open if name.endswith(".gz") else open
    with op(os.path.join(OUT, name), "wt", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, keys, delimiter="\t", restval=""); w.writeheader(); w.writerows(rows)
write("nearest_neighbours.tsv.gz", nn_rows); write("open_set_results.tsv", res_rows); write("thresholds_by_fold.tsv", thr_rows); write("paired_rbcL_cox1.tsv", paired_rows)
print("paired species", len(psp), file=sys.stderr)
print("done", file=sys.stderr)
