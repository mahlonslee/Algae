"""A synthetic pilot for trying the dashboard before real results exist.

Writes made-up euk_qc, algae_markers and genome_ani output for the 111 jobs of the real
shortlist (with the packages' own TSV writers, as the report tests do), runs the real
results report over it, and so produces the same files the PC will: pilot_report.json and
pilot_dashboard.html, marked SYNTHETIC on every page.

    python pilot_runner/dryrun/dashboard_demo.py OUT_FOLDER [--seed 7] [--jobs 111]

Needs the repository checkout (euk_qc, marker_placement and genome_ani next to
pilot_runner) and pytest installed, because it reuses the report tests' writers.
Nothing here is real biology: tiers, identities and calls are drawn at random.
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PR = HERE.parent
REPO = PR.parent
sys.path[:0] = [str(PR / "src"), str(PR / "tests")]

import test_results as T  # noqa: E402  (the report tests' writers for euk_qc and algae_markers output)
from conftest import base_config  # noqa: E402
from pilot_runner import results  # noqa: E402
from pilot_runner.config import config_from_dict  # noqa: E402
from pilot_runner.dashboard import render_dashboard  # noqa: E402
from pilot_runner.jobs import build_jobs  # noqa: E402
from pilot_runner.state import STAGES, StateStore  # noqa: E402

SHORTLIST = REPO / "research" / "pilot-shortlist" / "algae_pilot_shortlist.csv"
GENOME_ANI_SRC = REPO / "genome_ani" / "src"

# 9-rank PR2-style lineages (domain;supergroup;division;subdivision;class;order;family;genus;species)
L = {
    "Ostreococcus": "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Bathycoccaceae;Ostreococcus;Ostreococcus_tauri",
    "Bathycoccus": "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Bathycoccaceae;Bathycoccus;Bathycoccus_prasinos",
    "Micromonas": "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Mamiellaceae;Micromonas;Micromonas_pusilla",
    "Chlorella": "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Trebouxiophyceae;Chlorellales;Chlorellaceae;Chlorella;Chlorella_variabilis",
    "Auxenochlorella": "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Trebouxiophyceae;Chlorellales;Chlorellaceae;Auxenochlorella;Auxenochlorella_protothecoides",
    "Coccomyxa": "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Trebouxiophyceae;Trebouxiophyceae_X;Coccomyxaceae;Coccomyxa;Coccomyxa_subellipsoidea",
    "Chlamydomonas": "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Chlorophyceae;Chlamydomonadales;Chlamydomonadaceae;Chlamydomonas;Chlamydomonas_reinhardtii",
    "Monoraphidium": "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Chlorophyceae;Sphaeropleales;Selenastraceae;Monoraphidium;Monoraphidium_neglectum",
    "Cyanidioschyzon": "Eukaryota;Archaeplastida;Rhodophyta;Rhodophyta_X;Bangiophyceae;Cyanidiales;Cyanidiaceae;Cyanidioschyzon;Cyanidioschyzon_merolae",
    "Galdieria": "Eukaryota;Archaeplastida;Rhodophyta;Rhodophyta_X;Bangiophyceae;Cyanidiales;Galdieriaceae;Galdieria;Galdieria_sulphuraria",
    "Phaeodactylum": "Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae;Naviculales;Phaeodactylaceae;Phaeodactylum;Phaeodactylum_tricornutum",
    "Thalassiosira": "Eukaryota;TSAR;Stramenopiles;Gyrista;Mediophyceae;Thalassiosirales;Thalassiosiraceae;Thalassiosira;Thalassiosira_pseudonana",
    "Cyclotella": "Eukaryota;TSAR;Stramenopiles;Gyrista;Mediophyceae;Thalassiosirales;Stephanodiscaceae;Cyclotella;Cyclotella_cryptica",
    "Nannochloropsis": "Eukaryota;TSAR;Stramenopiles;Gyrista;Eustigmatophyceae;Eustigmatales;Monodopsidaceae;Nannochloropsis;Nannochloropsis_gaditana",
    "Aureococcus": "Eukaryota;TSAR;Stramenopiles;Gyrista;Pelagophyceae;Pelagomonadales;Pelagomonadales_X;Aureococcus;Aureococcus_anophagefferens",
    "Symbiodinium": "Eukaryota;TSAR;Alveolata;Dinoflagellata;Dinophyceae;Suessiales;Symbiodiniaceae;Symbiodinium;Symbiodinium_microadriaticum",
    "Emiliania": "Eukaryota;Haptista;Haptophyta;Haptophyta_X;Prymnesiophyceae;Isochrysidales;Noelaerhabdaceae;Emiliania;Emiliania_huxleyi",
    "Guillardia": "Eukaryota;Cryptista;Cryptophyta;Cryptophyta_X;Cryptophyceae;Pyrenomonadales;Geminigeraceae;Guillardia;Guillardia_theta",
}
HOST = "Eukaryota;Obazoa;Opisthokonta;Metazoa;Anthozoa;Scleractinia;Acroporidae;Acropora;Acropora_millepora"
CUT18 = (99.0, 97.0, 95.0, 92.0, 88.0)     # species, genus, family, order, class (written to the refs' meta.json)
CUTRB = (98.5, 95.0, 90.0, 87.0, 83.0)
NOV = ["known_species", "new_species_candidate", "new_genus_candidate", "new_family_candidate",
       "new_order_candidate", "new_class_or_deeper"]
CONTROL_OK = {"SRR37784535": ("Phaeodactylum", 27.0, 88.0), "ERR13834996": ("Nannochloropsis", 29.5, 93.0),
              "SRR7526649": ("Chlamydomonas", 104.0, 74.0), "ERR10493237": ("Chlorella", 46.0, 94.0)}


def ani_writer():
    sys.path.insert(0, str(GENOME_ANI_SRC))
    try:
        from genome_ani.db import write_tsv
        from genome_ani.search import BIN_COLUMNS
        return write_tsv, BIN_COLUMNS
    finally:
        sys.path.remove(str(GENOME_ANI_SRC))


def call_for(ident, cuts):
    for i, c in enumerate(cuts):
        if ident >= c:
            return NOV[i]
    return NOV[-1]


def truncate(lineage, call):
    """The lineage algae_markers reports: named only as deep as the identity supports."""
    keep = {"known_species": 9, "new_species_candidate": 8, "new_genus_candidate": 7,
            "new_family_candidate": 6, "new_order_candidate": 5, "new_class_or_deeper": 5}[call]
    return ";".join(lineage.split(";")[:keep])


def draw_identity(rng):
    r = rng.random()
    if r < 0.55:
        return round(rng.uniform(99.0, 100.0), 2)
    if r < 0.80:
        return round(rng.uniform(97.0, 99.0), 2)
    if r < 0.92:
        return round(rng.uniform(95.0, 97.0), 2)
    if r < 0.97:
        return round(rng.uniform(92.0, 95.0), 2)
    return round(rng.uniform(86.0, 92.0), 2)


def make_bin(rng, name, genus, tier=None, comp=None, nuc_mb=None, other_genus=None):
    """(qc row, bins.tsv row, placements, loci, ani row) for one nuclear bin."""
    if tier is None:
        tier = rng.choices(["HQ", "MQ", "LQ", "rejected"], [0.22, 0.38, 0.32, 0.08])[0]
    if comp is None:
        comp = {"HQ": rng.uniform(90, 99.5), "MQ": rng.uniform(50, 92), "LQ": rng.uniform(8, 50),
                "rejected": rng.uniform(20, 80)}[tier]
    dup = {"HQ": rng.uniform(0.1, 4.9), "MQ": rng.uniform(0.5, 9.8), "LQ": rng.uniform(0, 14),
           "rejected": rng.uniform(1, 18)}[tier]
    if tier == "MQ" and comp >= 90 and dup < 5:
        dup = rng.uniform(5.1, 9.5)
    nuc_bp = int((nuc_mb or rng.uniform(12, 90)) * 1e6)
    host = tier == "rejected" and rng.random() < 0.5
    lin_full = HOST if host else L.get(other_genus or genus) or L[rng.choice(sorted(L))]
    alga = "not_algal" if host else rng.choices(["alga", "algal_lineage_no_plastid"], [0.9, 0.1])[0]
    qc = T.qc(name, tier, round(comp, 1), round(dup, 2), alga=alga, lineage=lin_full.split(";")[4],
              nuclear_bp=nuc_bp, input_bp=int(nuc_bp * rng.uniform(1.05, 1.4)),
              removed_prokaryote_bp=int(nuc_bp * rng.uniform(0.02, 0.2)),
              plastid_bp=int(rng.uniform(90, 210) * 1e3), host_veto="Metazoa" if host else "",
              reasons="host veto: Metazoa" if host else "")
    pls, loci = [], []
    summ = {"bin": name}
    has18 = rng.random() < 0.85
    if has18:
        ident = 99.6 if host else draw_identity(rng)
        call = call_for(ident, CUT18)
        lin = truncate(lin_full, call)
        lid = f"{name}:18S_x:1"
        support = round(rng.uniform(0.55, 1.0), 2)
        pls.append(T.placement(lid, "18S", ident, lin_full, call, support=support,
                               flags="" if support > 0.7 else "weak_tree_support"))
        loci.append(T.locus(lid, name, "18S"))
        summ.update(n_18S=1, nuclear_lineage=lin, nuclear_novelty=call, nuclear_best_identity=ident)
        if host:
            summ["flags"] = "host_animal,no_plastid_marker"
    if not host and rng.random() < 0.7:
        ident = draw_identity(rng) - rng.uniform(0, 1.5)
        ident = round(max(80.0, ident), 2)
        call = call_for(ident, CUTRB)
        lid = f"{name}:rbcL_x:1"
        pls.append(T.placement(lid, "rbcL", ident, lin_full, call))
        loci.append(T.locus(lid, name, "rbcL"))
        summ.update(n_rbcL=1, plastid_lineage=truncate(lin_full, call), plastid_novelty=call,
                    plastid_best_identity=ident, photosynthetic_evidence=True)
    ani = None
    if tier in ("HQ", "MQ", "LQ") and not host:
        nov = summ.get("nuclear_novelty", "known_species")
        r = rng.random()
        if nov == "known_species" and r < 0.45:
            a = round(rng.uniform(95.2, 99.6), 2)
            ani = {"call": "known_species", "ani": a, "af": round(rng.uniform(0.4, 0.95), 3),
                   "flags": "ani_near_cutoff" if a < 96.5 else ""}
        elif r < 0.6:
            ani = {"call": "new_species", "ani": round(rng.uniform(80, 94.8), 2), "af": round(rng.uniform(0.25, 0.7), 3),
                   "flags": "ani_near_cutoff" if False else ""}
        else:
            ani = {"call": "no_close_genome", "ani": "", "af": "", "flags": ""}
        g = (other_genus or genus or "")
        sp = (L.get(g, "").split(";")[-1] or "").replace("_", " ")
        ani = {"bin": name, "bp": nuc_bp, "windows": nuc_bp // 10000, "assessed_windows": nuc_bp // 10100,
               "assessed_bp": int(nuc_bp * 0.99), "sampled_kmers": 150_000, "call": ani["call"],
               "ani": ani["ani"], "af_query": ani["af"], "af_ref": ani["af"],
               "best_ref": f"GCA_{rng.randint(100000, 999999)}.1" if ani["ani"] != "" else "",
               "best_organism": sp if ani["ani"] != "" else "",
               "best_group": L.get(g, ";;").split(";")[2] if ani["ani"] != "" else "",
               "references_hit": 1 if ani["ani"] != "" else 0, "flags": ani["flags"]}
    return qc, summ, pls, loci, ani


def refuse_real_report(out: Path) -> None:
    """Never write made-up results over a real report folder."""
    existing = out / "pilot_report.json"
    if existing.is_file():
        try:
            synthetic = json.loads(existing.read_text(encoding="utf-8-sig")).get("synthetic") is True
        except (OSError, ValueError, AttributeError):
            synthetic = False
        if not synthetic:
            raise SystemExit(f"{out} holds a real pilot_report.json; pick an empty folder for the synthetic demo")


def build(out: Path, seed: int, n_jobs: int) -> Path:
    refuse_real_report(out)
    rng = random.Random(seed)
    write_ani_tsv, ani_cols = ani_writer()
    work = Path(tempfile.mkdtemp(prefix="dash_demo_"))
    try:
        raw = base_config(work)
        rows = list(csv.DictReader(open(SHORTLIST, encoding="utf-8")))[:n_jobs]
        sl = work / "shortlist.csv"
        with open(sl, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        raw["paths"]["shortlist"] = str(sl)
        raw["paths"]["markers_src"] = str(T.MARKERS_SRC)
        raw["report"] = {"after_each_job": False, "out": str(out)}
        cfg = config_from_dict(raw)
        T.write_refs(Path(cfg.raw["place"]["refs"]))
        store = StateStore(cfg.state_dir)
        jobs = build_jobs(cfg)
        for job in jobs:
            acc = job.name
            genus = (job.info.get("dominant_genus") or "").strip()
            genus = genus if genus in L else ""
            ctl = CONTROL_OK.get(acc)
            r = rng.random()
            status = "done" if ctl or r < 0.80 else ("failed" if r < 0.88 else "pending")
            if job.slice.startswith("E") and acc == "ERR10493237":
                status = "pending"                        # the single-end control is skipped
            failed = rng.choice(["assemble", "bin", "qc", "place"]) if status == "failed" else None
            qcs, summs, pls, loci, anis = [], [], [], [], []
            n_bins = 0
            if status == "done" or failed in ("qc", "place"):
                n = rng.choices([0, 1, 2, 3, 4, 5], [0.08, 0.28, 0.28, 0.18, 0.11, 0.07])[0]
                for i in range(1, n + 1):
                    if ctl and i == 1:
                        g, mb, comp = ctl
                        q, s, p, lc, a = make_bin(rng, f"bin.{i}", g, tier="HQ" if comp >= 90 else "MQ",
                                                  comp=comp, nuc_mb=mb)
                        # a control is a known species: same 18S and plastid as its reference
                        s.update(nuclear_lineage=L[g], nuclear_novelty="known_species", nuclear_best_identity=99.9)
                        for pl in p:
                            pl.update(best_identity=99.9, novelty="known_species")
                        if "plastid_lineage" in s:
                            s.update(plastid_lineage=L[g], plastid_novelty="known_species", plastid_best_identity=99.9)
                    else:
                        other = genus if (genus and rng.random() < 0.6) else rng.choice(sorted(L))
                        q, s, p, lc, a = make_bin(rng, f"bin.{i}", genus, other_genus=other)
                    qcs.append(q); summs.append(s); pls += p; loci += lc
                    if a:
                        anis.append(a)
                    n_bins = n
                if rng.random() < 0.3:                     # a closed plastid circle placed on its own
                    g = genus or rng.choice(sorted(L))
                    ident = round(rng.uniform(97.5, 100), 2)
                    call = call_for(ident, CUTRB)
                    summs.append({"bin": "ns1circ0001", "n_rbcL": 1, "plastid_lineage": truncate(L[g], call),
                                  "plastid_novelty": call, "plastid_best_identity": ident,
                                  "photosynthetic_evidence": True})
                    pls.append(T.placement("ns1circ0001:rbcL_x:1", "rbcL", ident, L[g], call))
                    loci.append(T.locus("ns1circ0001:rbcL_x:1", "ns1circ0001", "rbcL"))
                root = (cfg.results_dir if status == "done" else cfg.work) / acc
                if qcs:
                    T.write_qc(root / "qc" / "euk_qc" / "summary.tsv", qcs)
                if status == "done" and summs:
                    T.write_markers(root / "placement", summs, pls, loci)
                if status == "done" and anis:
                    (root / "ani").mkdir(parents=True, exist_ok=True)
                    write_ani_tsv(root / "ani" / "ani.tsv", ani_cols, anis)

            hours = rng.uniform(2, 9)

            def f(st, status=status, failed=failed, hours=hours, n_bins=n_bins):
                st["status"] = status
                for s in STAGES:
                    st["stages"][s]["status"] = "done" if status == "done" else "pending"
                if failed:
                    i = STAGES.index(failed)
                    for s in STAGES[:i]:
                        st["stages"][s]["status"] = "done"
                    st["stages"][failed]["status"] = "failed"
                    st["error"] = {"assemble": "bm-graph exited with code 3: out of memory",
                                   "bin": "solver exited with code 1: no contigs above 1 kb",
                                   "qc": "diamond exited with code 1: database not found",
                                   "place": "algae_markers exited with code 1: blastn not found"}[failed]
                if status in ("done", "failed"):
                    st["stages"]["assemble"].update(seconds=hours * 3600 * 0.7,
                                                    facts={"peak_ram_gb": round(rng.uniform(18, 45), 1)})
                    st["stages"]["bin"].update(seconds=hours * 3600 * 0.2,
                                               facts={"bins": n_bins + rng.randint(3, 20),
                                                      "peak_ram_gb": round(rng.uniform(6, 16), 1)})
            store.update(acc, f)

        rep = {}
        out_dir = results.write_report(cfg, jobs, store, result=rep)
        # the report wrote pilot_dashboard.html; write it again marked as synthetic, and the JSON too
        rep_json = json.loads((out_dir / "pilot_report.json").read_text(encoding="utf-8"))
        rep_json["synthetic"] = True
        (out_dir / "pilot_report.json").write_text(json.dumps(rep_json, indent=1), encoding="utf-8")
        (out_dir / "pilot_dashboard.html").write_text(render_dashboard(rep_json, synthetic=True), encoding="utf-8")
        # mark the report's other files too, so none of them passes for real results
        note = "SYNTHETIC DATA: made-up pilot results from dryrun/dashboard_demo.py. No real sample is shown."
        md = out_dir / "pilot_report.md"
        md.write_text(f"> **{note}**\n\n" + md.read_text(encoding="utf-8"), encoding="utf-8")
        page = out_dir / "pilot_report.html"
        page.write_text(page.read_text(encoding="utf-8").replace(
            "<body>", f"<body><p style='background:#fff4d6;padding:8px;font-weight:600'>{note}</p>", 1), encoding="utf-8")
        for tsv in list(out_dir.glob("*.tsv")):
            if not tsv.name.startswith("SYNTHETIC_"):   # replace() overwrites a previous run's file, also on Windows
                tsv.replace(tsv.with_name("SYNTHETIC_" + tsv.name))
        (out_dir / "SYNTHETIC_DATA.txt").write_text(note + "\n", encoding="utf-8")
        return out_dir
    finally:
        shutil.rmtree(work, ignore_errors=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("out", help="folder for the synthetic report and dashboard")
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--jobs", type=int, default=111)
    a = ap.parse_args(argv)
    out = build(Path(a.out), a.seed, a.jobs)
    print(out / "pilot_dashboard.html")
    return 0


if __name__ == "__main__":
    sys.exit(main())
