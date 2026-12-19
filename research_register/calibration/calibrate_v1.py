"""Local marker calibration v1: empirical identity distributions per taxonomic relationship class.

Groups: Bacillariophyta (rbcL, cox1; Coscinodiscophyceae also reported alone) and Trebouxiophyceae (rbcL).
Inputs (local): GenBank barcodes (db/barcodes_2026-12-18), RefSeq 238 organelle genomes + protein gpff
(refs/organelle), NCBI taxdump (db/taxdump), pilot placement loci (pilot/results/*/placement/loci.fasta).
Compute: blastn / blastp (NCBI BLAST+), at most THREADS threads, one process at a time.

Pair classes: D0 same species + same strain id; D1 same species, different strain ids; D1u same species,
strain id missing on one side (cannot tell D0 from D1); D2 same genus; D3 same family; D4 same order;
D5 same class; D6 more distant; DU either side has an unresolved name (sp./cf./aff./uncultured or no
species rank). Percentiles describe where a value lies in a reference distribution; they are not probabilities.
"""
from __future__ import annotations

import collections, csv, gzip, hashlib, json, math, os, random, re, statistics, subprocess, sys

D = r"D:\Algae_Data"
OUT = os.path.join(D, "refs", "calibration_v1")
WORK = os.path.join(OUT, "work")
BIN = r"C:\bio\bin"
THREADS = "3"
MAX_PER_SPECIES = 6
MIN_COV = 0.70
random.seed(20261218)
os.makedirs(WORK, exist_ok=True)

def log(*a):
    print(*a, file=sys.stderr, flush=True)

# ------------------------------------------------------------------ taxonomy
parent, rank = {}, {}
with open(os.path.join(D, "db", "taxdump", "nodes.dmp")) as f:
    for line in f:
        p = line.split("\t|\t", 3); parent[p[0]] = p[1]; rank[p[0]] = p[2]
sci = {}
with open(os.path.join(D, "db", "taxdump", "names.dmp"), encoding="utf-8", errors="replace") as f:
    for line in f:
        p = line.split("\t|\t")
        if p[3].startswith("scientific name"):
            sci[p[0]] = p[1]
name2tax = {v: k for k, v in sci.items()}
merged = {}
mp = os.path.join(D, "db", "taxdump", "merged.dmp")
if os.path.exists(mp):
    for line in open(mp):
        a, b = line.split("\t|\t")[:2]; merged[a] = b.strip("\t|\n ")

def lineage(t):
    t = merged.get(t, t); out = {}
    seen = 0
    while t in parent and t != "1" and seen < 100:
        r = rank.get(t)
        if r in ("species", "genus", "family", "order", "class", "phylum") and r not in out:
            out[r] = t
        out.setdefault("_names", []).append(sci.get(t, ""))
        t = parent[t]; seen += 1
    return out

UNRES = re.compile(r"\b(sp\.|cf\.|aff\.|uncultured|unidentified|environmental)|\bsp$", re.I)

def strain_key(*vals):
    for v in vals:
        v = (v or "").strip()
        if v:
            return re.sub(r"[^a-z0-9]", "", v.lower())
    return ""

# ------------------------------------------------------------------ sequences
def read_fasta(p):
    seqs, name, buf = {}, None, []
    with (gzip.open(p, "rt") if p.endswith(".gz") else open(p, encoding="utf-8", errors="replace")) as f:
        for line in f:
            if line.startswith(">"):
                if name: seqs[name] = "".join(buf)
                name = line[1:].split()[0]; buf = []
            else:
                buf.append(line.strip().upper())
    if name: seqs[name] = "".join(buf)
    return seqs

BC = os.path.join(D, "db", "barcodes_2026-12-18")
meta = {r["accession"] + "|" + r["marker"]: r for r in csv.DictReader(open(os.path.join(BC, "barcodes_metadata.tsv"), encoding="utf-8"), delimiter="\t") if not r["duplicate_in_marker"]}
seqs = {}
for marker in ("rbcL", "cox1"):
    for acc, s in read_fasta(os.path.join(BC, f"{marker}_barcodes.fasta")).items():
        seqs[(acc, marker)] = s

recs = []  # one dict per sequence
for (acc, marker), s in seqs.items():
    m = meta.get(acc + "|" + marker)
    if not m or m["query_group"] not in ("Bacillariophyta", "Trebouxiophyceae"):
        continue
    recs.append(dict(id=f"{acc}|{marker}", acc=acc, marker=marker, source="GenBank", organism=m["organism"], taxid=m["taxid"],
                     strain=strain_key(m["strain"], m["culture_collection"], m["isolate"], m["specimen_voucher"]),
                     env=m["environmental"], seq=s))

# RefSeq organelle CDS via gpff coded_by (rbcL from plastids; cox1 from mitochondria)
ORG = os.path.join(D, "refs", "organelle")
inv = {r["acc"]: r for r in csv.DictReader(open(os.path.join(ORG, "inventory", "algal_records.tsv"), encoding="utf-8"), delimiter="\t")
       if r["group"] in ("Bacillariophyta", "Trebouxiophyceae")}
want = collections.defaultdict(list)  # genome acc -> [(marker, coords)]
for fn in sorted(os.listdir(ORG)):
    if not re.match(r"(plastid|mitochondrion)\.\d+\.protein\.gpff\.gz$", fn): continue
    src = gene = cb = None
    with gzip.open(os.path.join(ORG, fn), "rt", errors="replace") as f:
        for line in f:
            if line.startswith("LOCUS"): src = gene = cb = None
            elif line.startswith("DBSOURCE"):
                mm = re.search(r"accession\s+(\S+)", line); src = mm.group(1) if mm else None
            elif gene is None and "/gene=" in line: gene = line.split("/gene=", 1)[1].strip().strip('"').lower()
            elif "/coded_by=" in line: cb = line.split("/coded_by=", 1)[1].strip().strip('"')
            elif line.startswith("//"):
                if src in inv and gene in ("rbcl", "cox1", "coi", "cox1a") and cb and "join" not in cb:
                    want[src].append(("rbcL" if gene == "rbcl" else "cox1", cb))
n_rs = 0
for fn in sorted(os.listdir(ORG)):
    if not fn.endswith(".genomic.fna.gz") or not want: continue
    name, buf = None, []
    def take(name, buf):
        global n_rs
        if name in want:
            g = "".join(buf)
            for marker, cb in want[name]:
                mm = re.search(r"(complement\()?[^:]+:<?(\d+)\.\.>?(\d+)", cb)
                if not mm: continue
                a, b = int(mm.group(2)), int(mm.group(3)); s = g[a - 1:b]
                if mm.group(1):
                    s = s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
                r = inv[name]
                recs.append(dict(id=f"{name}|{marker}", acc=name, marker=marker, source="RefSeq238", organism=r["submitted_org"],
                                 taxid=r["taxid"], strain=strain_key(r["strain"]), env="", seq=s))
                n_rs += 1
    with gzip.open(os.path.join(ORG, fn), "rt") as f:
        for line in f:
            if line[0] == ">":
                if name: take(name, buf)
                name = line[1:].split()[0]; buf = []
            elif name in want:
                buf.append(line.strip().upper())
        if name: take(name, buf)
log("RefSeq CDS added", n_rs)

# ------------------------------------------------------------------ annotate taxonomy
for r in recs:
    L = lineage(r["taxid"]) if r["taxid"] else {}
    names = set(L.get("_names", []))
    r["group"] = "Bacillariophyta" if "Bacillariophyta" in names else ("Trebouxiophyceae" if "Trebouxiophyceae" in names else "")
    r["coscino"] = "Coscinodiscophyceae" in names
    for k in ("species", "genus", "family", "order", "class"):
        r[k] = L.get(k, "")
    r["species_name"] = sci.get(r["species"], "")
    r["genus_name"] = sci.get(r["genus"], "")
    r["unresolved"] = bool(UNRES.search(r["organism"]) or UNRES.search(r["species_name"] or "") or not r["species"] or r["env"] == "yes")
recs = [r for r in recs if r["group"] and len(r["seq"]) >= 100]
log("sequences", len(recs), collections.Counter((r["group"], r["marker"]) for r in recs))

# ------------------------------------------------------------------ subsample (cap per species, keep distinct strains)
def subsample(rs):
    by = collections.defaultdict(list)
    for r in rs: by[r["species"] or ("U" + r["id"])].append(r)
    keep = []
    for sp, lst in by.items():
        lst.sort(key=lambda r: (-(r["source"] == "RefSeq238"), -len(r["seq"])))
        chosen, keys = [], set()
        for r in lst:  # distinct strain ids first
            k = r["strain"] or ("?" + r["id"])
            if k not in keys and len(chosen) < MAX_PER_SPECIES:
                chosen.append(r); keys.add(k)
        keep += chosen
    return keep

# ------------------------------------------------------------------ translation
CODON = {}
bases = "TCAG"; aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i = 0
for a in bases:
    for b in bases:
        for c in bases:
            CODON[a + b + c] = aas[i]; i += 1
def translate(s, table):
    out = []
    for j in range(0, len(s) - 2, 3):
        c = s[j:j + 3]; aa = CODON.get(c, "X")
        if table == 4 and c == "TGA": aa = "W"
        out.append(aa)
    return "".join(out)
def clean_protein(s, marker):
    table = 4 if marker == "cox1" else 11
    rc = s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))
    best = None
    for strand in (s, rc):
        for fr in range(3):
            p = translate(strand[fr:], table).rstrip("*")
            if "*" not in p and (best is None or len(p) > len(best)):
                best = p
    if best and len(best) >= 0.9 * (len(s) // 3) - 2:
        return best
    return None

# ------------------------------------------------------------------ BLAST helpers
def run_allvsall(rs, tag, prog):
    """All-vs-all within rs; returns {(idA,idB): (pident, aln_len, cov_shorter)} best HSP per unordered pair."""
    idx = {}; text = []
    for k, r in enumerate(rs):
        s = r["prot"] if prog == "blastp" else r["seq"]
        if not s: continue
        idx[f"s{k}"] = r; text.append(f">s{k}\n{s}\n")
    if len(idx) < 2: return {}
    text = "".join(text)
    tag = tag + "_" + hashlib.sha256(text.encode()).hexdigest()[:8]  # cache name follows the FASTA content
    fa = os.path.join(WORK, tag + (".faa" if prog == "blastp" else ".fna"))
    with open(fa, "w") as f: f.write(text)
    out = os.path.join(WORK, tag + f".{prog}.tsv")
    if not os.path.exists(out):
        subprocess.run([os.path.join(BIN, "makeblastdb.exe"), "-in", fa, "-dbtype", "prot" if prog == "blastp" else "nucl", "-out", fa + ".db"], check=True, capture_output=True)
        args = [os.path.join(BIN, prog + ".exe"), "-query", fa, "-db", fa + ".db", "-num_threads", THREADS, "-evalue", "1e-5",
                "-max_target_seqs", str(len(idx)), "-outfmt", "6 qseqid sseqid pident length qlen slen bitscore nident", "-out", out]
        if prog == "blastn":
            args += ["-task", "dc-megablast", "-dust", "no"]
        subprocess.run(args, check=True, capture_output=True)
    best = {}
    with open(out) as f:
        for line in f:
            q, s, pid, L, ql, sl, bits, nid = line.split("\t")
            if q == s: continue
            a, b = (q, s) if q < s else (s, q)
            cov = int(L) / min(int(ql), int(sl))
            v = (float(bits), 100.0 * int(nid) / int(L), int(L), min(cov, 1.0))
            if (a, b) not in best or v[0] > best[(a, b)][0]:
                best[(a, b)] = v
    return {(idx[a]["id"], idx[b]["id"]): v[1:] for (a, b), v in best.items() if a in idx and b in idx}

def pair_class(x, y):
    if x["unresolved"] or y["unresolved"]: return "DU"
    if x["species"] == y["species"]:
        if x["strain"] and y["strain"]:
            return "D0" if x["strain"] == y["strain"] else "D1"
        return "D1u"
    for code, k in (("D2", "genus"), ("D3", "family"), ("D4", "order"), ("D5", "class")):
        if x[k] and x[k] == y[k]: return code
    return "D6"

def pctl(v, p):
    if not v: return None
    v = sorted(v); k = (len(v) - 1) * p / 100; lo = math.floor(k); hi = math.ceil(k)
    return round(v[lo] + (v[hi] - v[lo]) * (k - lo), 2)

def describe(vals):
    return {f"p{p}": pctl(vals, p) for p in (0, 5, 25, 50, 75, 95, 100)} if vals else {}

# ------------------------------------------------------------------ main loop
SETS = [("Bacillariophyta", "rbcL"), ("Bacillariophyta", "cox1"), ("Trebouxiophyceae", "rbcL")]
pairs_out = []
stats_rows, loso_rows, place_rows, gap_rows = [], [], [], []
byid = {r["id"]: r for r in recs}
summary = {}

for grp, marker in SETS:
    allr = [r for r in recs if r["group"] == grp and r["marker"] == marker]
    sub = subsample(allr)
    for r in sub:
        r["prot"] = clean_protein(r["seq"], marker)
    log(grp, marker, "all", len(allr), "subsample", len(sub), "clean translations", sum(1 for r in sub if r["prot"]))
    fam = collections.defaultdict(list)
    for r in sub:
        # no family and no order: a singleton bucket (the record id), not one shared "none" bucket
        fam[r["family"] or (("order:" + r["order"]) if r["order"] else "single:" + r["id"])].append(r)
    pairs = {}
    for fk, rs in sorted(fam.items(), key=lambda x: -len(x[1])):
        if len(rs) < 2: continue
        tag = f"{grp}_{marker}_{re.sub(r'[^A-Za-z0-9]', '_', fk)}"
        nt = run_allvsall(rs, tag, "blastn"); aa = run_allvsall(rs, tag, "blastp")
        for k, v in nt.items():
            pairs[k] = dict(nt=v, aa=aa.get(k) or aa.get((k[1], k[0])))
    # cross-family: one sequence per genus (longest)
    reps = {}
    for r in sub:
        g = r["genus"] or r["id"]
        if g not in reps or len(r["seq"]) > len(reps[g]["seq"]): reps[g] = r
    cross = run_allvsall(list(reps.values()), f"{grp}_{marker}_genus_reps", "blastn")
    cross_aa = run_allvsall(list(reps.values()), f"{grp}_{marker}_genus_reps", "blastp")
    for k, v in cross.items():
        a, b = byid[k[0]], byid[k[1]]
        if a["family"] != b["family"] or not a["family"]:
            pairs.setdefault(k, dict(nt=v, aa=cross_aa.get(k) or cross_aa.get((k[1], k[0]))))
    # classify and filter
    rows = []
    for (ia, ib), v in pairs.items():
        a, b = byid[ia], byid[ib]
        pid, L, cov = v["nt"]
        if cov < MIN_COV: continue
        c = pair_class(a, b)
        aa = v["aa"] if v["aa"] and v["aa"][2] >= MIN_COV else None
        rows.append(dict(group=grp, marker=marker, a=ia, b=ib, cls=c, nt=round(pid, 2), aln=L, cov=round(cov, 3),
                         aa=round(aa[0], 2) if aa else None, sp_a=a["species"], sp_b=b["species"], gen_a=a["genus"], gen_b=b["genus"],
                         cos=(a["coscino"] and b["coscino"])))
    pairs_out += rows
    log(grp, marker, "pairs kept", len(rows), collections.Counter(r["cls"] for r in rows))

    # ---- statistics per subset (all, and Coscinodiscophyceae for diatoms)
    subsets = [("all", rows)] + ([("Coscinodiscophyceae", [r for r in rows if r["cos"]])] if grp == "Bacillariophyta" else [])
    for sname, rr in subsets:
        for cls in ("D0", "D1", "D1u", "D2", "D3", "D4", "D5", "D6", "DU"):
            cr = [r for r in rr if r["cls"] == cls]
            for seqtype in ("nt", "aa"):
                vals = [r[seqtype] for r in cr if r[seqtype] is not None]
                if not vals: continue
                # species-balanced: median per species pair (unordered); genus-balanced: median per genus pair
                spb = collections.defaultdict(list); gnb = collections.defaultdict(list)
                for r in cr:
                    if r[seqtype] is None: continue
                    spb[tuple(sorted((r["sp_a"], r["sp_b"])))].append(r[seqtype])
                    gnb[tuple(sorted((r["gen_a"], r["gen_b"])))].append(r[seqtype])
                sv = [statistics.median(x) for x in spb.values()]; gv = [statistics.median(x) for x in gnb.values()]
                ids = {r["a"] for r in cr} | {r["b"] for r in cr}
                base = dict(group=grp, subset=sname, marker=marker, seq_type=seqtype, cls=cls, n_pairs=len(vals),
                            n_accessions=len(ids), n_strains=len({byid[i]["strain"] or i for i in ids}),
                            n_species=len({byid[i]["species"] for i in ids if byid[i]["species"]}),
                            n_genera=len({byid[i]["genus"] for i in ids if byid[i]["genus"]}))
                for wname, vv in (("pair", vals), ("species_balanced", sv), ("genus_balanced", gv)):
                    stats_rows.append(dict(base, weighting=wname, n_units=len(vv), **describe(vv)))
        # gap / overlap D1 vs D2 (nt and aa), with and without the most-sampled genus
        for seqtype in ("nt", "aa"):
            d1 = [r for r in rr if r["cls"] == "D1" and r[seqtype] is not None]
            d2 = [r for r in rr if r["cls"] == "D2" and r[seqtype] is not None]
            if not d1 or not d2:
                gap_rows.append(dict(group=grp, subset=sname, marker=marker, seq_type=seqtype, n_D1=len(d1), n_D2=len(d2), note="too few pairs"))
                continue
            gcount = collections.Counter([r["gen_a"] for r in d1 + d2])
            top = gcount.most_common(1)[0][0]
            for drop in ("", top):
                a1 = [r[seqtype] for r in d1 if r["gen_a"] != drop]; a2 = [r[seqtype] for r in d2 if r["gen_a"] != drop]
                if not a1 or not a2: continue
                lo, hi = max(pctl(a1, 5), pctl(a2, 5)), min(pctl(a1, 95), pctl(a2, 95))
                frac_d2_above_d1p5 = sum(1 for x in a2 if x >= pctl(a1, 5)) / len(a2)
                frac_d1_below_d2p95 = sum(1 for x in a1 if x <= pctl(a2, 95)) / len(a1)
                gap_rows.append(dict(group=grp, subset=sname, marker=marker, seq_type=seqtype, dropped_genus=sci.get(drop, drop) if drop else "",
                                     top_genus_share=round(gcount[top] / sum(gcount.values()), 3) if not drop else "",
                                     n_D1=len(a1), n_D2=len(a2), D1_p5=pctl(a1, 5), D1_p50=pctl(a1, 50), D2_p50=pctl(a2, 50), D2_p95=pctl(a2, 95),
                                     overlap_low=lo if lo <= hi else "", overlap_high=hi if lo <= hi else "",
                                     gap=("yes" if pctl(a1, 5) > pctl(a2, 95) else "no"),
                                     frac_D2_pairs_at_or_above_D1_p5=round(frac_d2_above_d1p5, 3),
                                     frac_D1_pairs_at_or_below_D2_p95=round(frac_d1_below_d2p95, 3)))
    # ---- flags
    d1 = [r for r in rows if r["cls"] == "D1"]; d2 = [r for r in rows if r["cls"] == "D2"]
    sp_d1 = {r["sp_a"] for r in d1}; gen_d2 = {r["gen_a"] for r in d2}
    flags = []
    if len(sp_d1) < 10 or len(gen_d2) < 5: flags.append("SPARSE")
    gc = collections.Counter(r["gen_a"] for r in d1 + d2)
    if gc and gc.most_common(1)[0][1] / sum(gc.values()) > 0.5: flags.append("UNBALANCED")
    g = [x for x in gap_rows if x["group"] == grp and x["marker"] == marker and x["subset"] == "all" and x.get("seq_type") == "nt" and not x.get("dropped_genus") and "gap" in x]
    if g and g[0]["gap"] == "no": flags.append("OVERLAPPING")
    unres = sum(1 for r in allr if r["unresolved"]) / max(1, len(allr))
    if unres > 0.2: flags.append("TAXONOMY_UNCERTAIN")
    if not ({"SPARSE", "OVERLAPPING"} & set(flags)): flags.append("CALIBRATED")
    summary[(grp, marker)] = dict(flags=flags, n_seq=len(allr), n_sub=len(sub), species_D1=len(sp_d1), genera_D2=len(gen_d2), unresolved_frac=round(unres, 3))

    # ---- leave-one-species-out and same-species check (nt, pair-weighted thresholds)
    v1 = [r["nt"] for r in d1]; v2 = [r["nt"] for r in d2]
    if v1 and v2:
        t_same, t_diff = pctl(v2, 95), pctl(v1, 5)   # above D2 p95 -> "same species"; below D1 p5 -> "different species"
        def call(x):
            if x > t_same and x >= t_diff: return "same_species"
            if x < t_diff and x <= t_same: return "different_species"
            return "unresolved"
        nbr = collections.defaultdict(list)
        for r in rows:
            if r["cls"] in ("DU",): continue
            nbr[r["a"]].append((r["nt"], r["b"], r["cls"])); nbr[r["b"]].append((r["nt"], r["a"], r["cls"]))
        test_species = sorted(sp_d1); random.shuffle(test_species)
        for sp in test_species[:300]:
            members = [r for r in sub if r["species"] == sp]
            q = members[0]
            others = [(x, o, c) for x, o, c in nbr[q["id"]] if byid[o]["species"] != sp]
            same = [(x, o, c) for x, o, c in nbr[q["id"]] if byid[o]["species"] == sp and c == "D1"]
            if others:
                x, o, c = max(others)
                loso_rows.append(dict(group=grp, marker=marker, test="hidden_species", species=sci.get(sp, sp), query=q["id"], nearest=o,
                                      nearest_species=byid[o]["species_name"], nearest_class=c, nt=x, call=call(x), truth="different_species"))
            if same:
                x, o, c = max(same)
                loso_rows.append(dict(group=grp, marker=marker, test="same_species_present", species=sci.get(sp, sp), query=q["id"], nearest=o,
                                      nearest_species=byid[o]["species_name"], nearest_class=c, nt=x, call=call(x), truth="same_species"))
        summary[(grp, marker)].update(t_same_D2p95=t_same, t_diff_D1p5=t_diff)

# ------------------------------------------------------------------ place pilot bins (rbcL)
BINS = [("SRR31273042", "ns1bin0077", "Bacillariophyta", "unresolved"), ("SRR35626486", "ns1bin0202", "Trebouxiophyceae", "unresolved"),
        ("SRR37784535", "ns1bin0012", "Bacillariophyta", "control"), ("SRR6470674", "ns1bin0169", "Bacillariophyta", "control"),
        ("SRR12886061", "ns1bin0073", "Trebouxiophyceae", "control"), ("SRR10948661", "ns1bin0040", "Trebouxiophyceae", "control")]
for job, b, grp, role in BINS:
    lf = os.path.join(D, "pilot", "results", job, "placement", "loci.fasta")
    if not os.path.exists(lf):
        place_rows.append(dict(job=job, bin=b, note="loci.fasta missing")); continue
    loci = {k: v for k, v in read_fasta(lf).items() if k.startswith(b + ":rbcL_plastid")}
    if not loci:
        place_rows.append(dict(job=job, bin=b, note="no rbcL_plastid locus")); continue
    lid, lseq = max(loci.items(), key=lambda kv: len(kv[1]))
    q = os.path.join(WORK, f"bin_{job}_{b}.fna"); open(q, "w").write(f">{lid}\n{lseq}\n")
    refs = [r for r in recs if r["group"] == grp and r["marker"] == "rbcL"]
    dbfa = os.path.join(WORK, f"ALL_{grp}_rbcL.fna")
    if not os.path.exists(dbfa + ".db.nin") and not os.path.exists(dbfa + ".db.00.nin"):
        with open(dbfa, "w") as f:
            for r in refs: f.write(f">{r['id']}\n{r['seq']}\n")
        subprocess.run([os.path.join(BIN, "makeblastdb.exe"), "-in", dbfa, "-dbtype", "nucl", "-out", dbfa + ".db"], check=True, capture_output=True)
    out = subprocess.run([os.path.join(BIN, "blastn.exe"), "-task", "dc-megablast", "-query", q, "-db", dbfa + ".db", "-num_threads", THREADS,
                          "-max_target_seqs", "200", "-evalue", "1e-10", "-outfmt", "6 qseqid sseqid pident length qlen slen bitscore nident"],
                         check=True, capture_output=True, text=True).stdout
    hits = {}
    for line in out.splitlines():
        _, s, pid, L, ql, sl, bits, nid = line.split("\t")
        cov = int(L) / min(int(ql), int(sl))
        if cov < MIN_COV: continue
        v = (100.0 * int(nid) / int(L), int(L), cov)
        if s not in hits or v[0] > hits[s][0]: hits[s] = v
    ranked = sorted(hits.items(), key=lambda kv: -kv[1][0])
    resolved = [(s, v) for s, v in ranked if not byid[s]["unresolved"]]
    top = ranked[0] if ranked else None; topn = resolved[0] if resolved else None
    smr = summary.get((grp, "rbcL"), {})
    d1v = sorted(r["nt"] for r in pairs_out if r["group"] == grp and r["marker"] == "rbcL" and r["cls"] == "D1")
    d2v = sorted(r["nt"] for r in pairs_out if r["group"] == grp and r["marker"] == "rbcL" and r["cls"] == "D2")
    def pos(x, v): return round(100 * sum(1 for y in v if y <= x) / len(v), 1) if v else None
    row = dict(job=job, bin=b, role=role, group=grp, locus=lid, locus_len=len(lseq))
    if top:
        row.update(best_any=top[0], best_any_org=byid[top[0]]["organism"], best_any_nt=round(top[1][0], 2), best_any_aln=top[1][1], best_any_cov=round(top[1][2], 3))
    if topn:
        x = topn[1][0]
        row.update(best_named=topn[0], best_named_org=byid[topn[0]]["organism"], best_named_genus=byid[topn[0]]["genus_name"],
                   best_named_nt=round(x, 2), best_named_aln=topn[1][1], best_named_cov=round(topn[1][2], 3),
                   position_in_D1_pct=pos(x, d1v), position_in_D2_pct=pos(x, d2v),
                   D1_p5=smr.get("t_diff_D1p5"), D2_p95=smr.get("t_same_D2p95"),
                   reading=("above the D2 95th percentile and at or above the D1 5th percentile: within-species range only" if x > smr.get("t_same_D2p95", 101) and x >= smr.get("t_diff_D1p5", 0)
                            else "below the D1 5th percentile: outside the within-species range" if x < smr.get("t_diff_D1p5", 0) and x <= smr.get("t_same_D2p95", 101)
                            else "in the D1/D2 overlap: species not resolved by this marker"))
        same_sp = [s for s, v in resolved if byid[s]["species"] == byid[topn[0]]["species"]]
        row["n_hits_best_species"] = len(same_sp)
    place_rows.append(row)

# ------------------------------------------------------------------ write
def write(name, rows):
    if not rows: return
    opener = (lambda p: gzip.open(p, "wt", newline="", encoding="utf-8")) if name.endswith(".gz") else (lambda p: open(p, "w", newline="", encoding="utf-8"))
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with opener(os.path.join(OUT, name)) as f:
        w = csv.DictWriter(f, keys, delimiter="\t", restval=""); w.writeheader(); w.writerows(rows)
write("pairs.tsv.gz", pairs_out)
write("distributions.tsv", stats_rows)
write("d1_d2_overlap.tsv", gap_rows)
write("loso.tsv", loso_rows)
write("bin_placement.tsv", place_rows)
lsum = []
for (grp, marker), s in summary.items():
    for test in ("hidden_species", "same_species_present"):
        rr = [r for r in loso_rows if r["group"] == grp and r["marker"] == marker and r["test"] == test]
        if not rr: continue
        res = [r for r in rr if r["call"] != "unresolved"]; ok = [r for r in res if r["call"] == r["truth"]]
        lsum.append(dict(group=grp, marker=marker, test=test, n=len(rr), resolved=len(res), decision_coverage=round(len(res) / len(rr), 3),
                         correct=len(ok), conditional_accuracy=round(len(ok) / len(res), 3) if res else ""))
write("loso_summary.tsv", lsum)
json.dump({f"{k[0]}|{k[1]}": v for k, v in summary.items()}, open(os.path.join(OUT, "summary.json"), "w"), indent=1)
log("done")
