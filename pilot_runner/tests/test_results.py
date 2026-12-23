"""The results report, on synthetic pilot output written in the real formats of euk_qc
(PR 1) and algae_markers (PR 3): their column lists are imported from the packages, so a
renamed column in either breaks these tests rather than the report on the PC."""

import csv
import dataclasses
import json
import os
import subprocess
import sys
import types
from pathlib import Path

import pytest

from conftest import base_config
from pilot_runner import results
from pilot_runner.config import ConfigError, config_from_dict
from pilot_runner.jobs import build_jobs
from pilot_runner.report import write_summary
from pilot_runner.state import STAGES, StateStore

REPO = Path(__file__).resolve().parents[2]
EUK_QC_SRC = REPO / "euk_qc" / "src"
MARKERS_SRC = REPO / "marker_placement" / "src"
SRC = str(Path(__file__).resolve().parents[1] / "src")


def _purge():
    for k in [k for k in sys.modules if k.split(".")[0] in ("algae_markers", "euk_qc")]:
        del sys.modules[k]


@pytest.fixture(autouse=True)
def clean_modules():
    _purge()
    yield
    _purge()


def real_writers():
    """The euk_qc and algae_markers TSV writers, so serialisation (lists, None, flags) is
    exactly what the PC will see."""
    sys.path[:0] = [str(EUK_QC_SRC), str(MARKERS_SRC)]
    try:
        from euk_qc.cli import SUMMARY_COLUMNS, write_summary as qc_write
        from algae_markers.extract import Locus
        from algae_markers.pipeline import BinSummary, _write_tsv
        from algae_markers.place import Placement
        return SUMMARY_COLUMNS, qc_write, _write_tsv, BinSummary, Placement, Locus
    finally:
        del sys.path[:2]
        _purge()


QC_COLS, QC_WRITE, MK_WRITE, BinSummary, Placement, Locus = real_writers()


def _organelle_columns():
    sys.path[:0] = [str(EUK_QC_SRC)]
    try:
        from euk_qc.organelles import FILE_COLUMNS, PAIRED_COLUMNS
        return FILE_COLUMNS, PAIRED_COLUMNS
    finally:
        del sys.path[:1]
        _purge()


ORG_COLS, PAIRED_COLS = _organelle_columns()


def write_organelles(root: Path, files, paired=()):
    """qc/organelles/organelles.tsv and paired.tsv, with euk_qc's own column lists."""
    d = root / "qc" / "organelles"
    d.mkdir(parents=True, exist_ok=True)
    for name, cols, rows in (("organelles.tsv", ORG_COLS, files), ("paired.tsv", PAIRED_COLS, paired)):
        lines = ["\t".join(cols)]
        for r in rows:
            unknown = set(r) - set(cols)
            assert not unknown, f"test writes columns euk_qc organelles does not have: {unknown}"
            lines.append("\t".join(str(r.get(c, "")) for c in cols))
        (d / name).write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_qc(path: Path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    out = []
    for r in rows:
        unknown = set(r) - set(QC_COLS)
        assert not unknown, f"test writes columns euk_qc does not have: {unknown}"
        mk = {k: r.get(k) for k in ("completeness", "duplication", "duplication_effective", "strict_score")}
        out.append({**r, "markers": mk, "markers_before_cleaning": {},
                    "chimera": {"status": r.get("chimera", "pass")},
                    "nuclear_rrna": r.get("nuclear_rrna", []), "flags": _split(r.get("flags", ""), "|"),
                    "reasons": _split(r.get("reasons", ""), "|")})
    QC_WRITE(path, out)


def _split(text, sep):
    return [x.strip() for x in (text or "").split(sep) if x.strip()]


def _full(cls, row, required):
    names = [f.name for f in dataclasses.fields(cls)]
    unknown = set(row) - set(names) - {"length", "partial"}
    assert not unknown, f"test writes fields {cls.__name__} does not have: {unknown}"
    obj = cls(**{k: row.get(k, required.get(k)) for k in required})
    for k, v in row.items():
        if k in names:
            setattr(obj, k, _split(v, ",") if k == "flags" and isinstance(v, str) else v)
    return obj


def write_markers(folder: Path, bins, pls, loci):
    folder.mkdir(parents=True, exist_ok=True)
    MK_WRITE(folder / "bins.tsv", [_full(BinSummary, b, {"bin": ""}).__dict__ for b in bins])
    MK_WRITE(folder / "placements.tsv",
             [_full(Placement, p, {"locus_id": "", "marker": "", "query_length": 1700}).to_dict() for p in pls])
    req = {"bin": "", "contig": "c1", "start": 1, "end": 1700, "strand": "+", "seed_class": "x", "marker": None,
           "seed": "s", "seed_coverage": 1.0, "chain_bits": 100.0, "runner_up_class": None, "runner_up_bits": 0.0}
    MK_WRITE(folder / "loci.tsv", [{k: v for k, v in _full(Locus, l, req).to_dict().items() if k != "sequence"}
                                   for l in loci])


OST = "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Bathycoccaceae;Ostreococcus;Ostreococcus_tauri"
MANT = "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Mamiellaceae;Mantoniella;Mantoniella_squamata"
CYAN = "Eukaryota;Archaeplastida;Rhodophyta;Rhodophyta_X;Bangiophyceae;Cyanidiales;Cyanidiaceae;Galdieria;Galdieria_sulphuraria"
CORAL = "Eukaryota;Obazoa;Opisthokonta;Metazoa;Anthozoa;Scleractinia;Acroporidae;Acropora;Acropora_sp."
DIATOM = "Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae;Naviculales;Naviculaceae;Navicula;Navicula_sp."


def qc(bin, tier, comp, dup, alga="alga", lineage="", **kw):
    return {"bin": bin, "tier": tier, "completeness": comp, "duplication_effective": dup, "alga_call": alga,
            "lineage": lineage, "input_bp": 30_000_000, "nuclear_bp": 25_000_000, "plastid_bp": 70_000,
            "removed_prokaryote_bp": 3_000_000, "removed_host_bp": 0, "removed_foreign_eukaryote_bp": 0,
            "chimera": "pass", "host_veto": "", **kw}


def placement(locus, marker, ident, ref_lin, novelty, tree_lin="", support="", flags=""):
    return {"locus_id": locus, "marker": marker, "query_length": 1700, "n_hits": 50, "best_ref": "REF|x",
            "best_identity": ident, "best_ref_lineage": ref_lin, "blast_lineage": ref_lin,
            "novelty": novelty, "tree_lineage": tree_lin or ref_lin, "tree_support": support, "flags": flags}


def locus(locus_id, bin, marker):
    return {"locus_id": locus_id, "bin": bin, "marker": marker, "contig": "c1", "start": 1, "end": 1700}


def write_job(root: Path, qcs, bins, pls, loci, placement_dir="placement"):
    write_qc(root / "qc" / "euk_qc" / "summary.tsv", qcs)
    write_markers(root / placement_dir, bins, pls, loci)


SHORTLIST = [
    # rank, acc, slice, dominant_genus, habitat
    (1, "SRR0000001", "E_positive_control", "Ostreococcus", "marine"),
    (2, "SRR0000002", "A_coverage_ready", "Galdieria", "acid_hot"),
    (3, "SRR0000003", "A_coverage_ready", "Acropora", "coral"),
    (4, "SRR0000004", "C_habitat_explore", "Navicula", "pond"),
]


def setup(tmp: Path, **report):
    raw = base_config(tmp)
    sl = tmp / "shortlist.csv"
    with open(sl, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["rank", "acc", "slice", "gbp_total", "librarylayout", "dominant_genus", "habitat"])
        for r in SHORTLIST:
            w.writerow([r[0], r[1], r[2], 5.0, "PAIRED", r[3], r[4]])
    raw["paths"]["shortlist"] = str(sl)
    raw["paths"]["markers_src"] = str(MARKERS_SRC)
    raw["report"] = {"after_each_job": False, **report}
    raw["coassembly"] = [{"name": "pond set", "runs": ["SRR0000002", "SRR0000004"]}]
    cfg = config_from_dict(raw)
    store = StateStore(cfg.state_dir)
    write_refs(Path(cfg.raw["place"]["refs"]))

    def state(job, status, failed=None, hours=2.0, bins=3):
        def f(st):
            st["status"] = status
            for s in STAGES:
                st["stages"][s]["status"] = "done" if status == "done" else "pending"
            if failed:
                i = STAGES.index(failed)
                for s in STAGES[:i]:
                    st["stages"][s]["status"] = "done"
                st["stages"][failed]["status"] = "failed"
                st["error"] = "algae_markers exited with code 1: blastn not found"
            if status in ("done", "failed"):
                st["stages"]["assemble"].update(seconds=hours * 3600, facts={"peak_ram_gb": 41.5})
                st["stages"]["bin"]["facts"] = {"bins": bins, "peak_ram_gb": 12.0}
        store.update(job, f)

    # 1: positive control, Ostreococcus recovered as a known species; a host bin; a plastid circle
    write_job(cfg.results_dir / "SRR0000001",
              [qc("bin.1", "HQ", 96.1, 1.2, lineage="Chlorophyta"),
               qc("bin.2", "rejected", 40.0, 2.0, alga="not_algal", host_veto="coral host",
                  reasons="host veto: Metazoa")],
              [{"bin": "bin.1", "n_18S": 1, "n_16S_plastid": 1, "nuclear_lineage": OST,
                "nuclear_novelty": "known_species", "nuclear_best_identity": 100.0, "plastid_lineage": OST,
                "plastid_novelty": "known_species", "plastid_best_identity": 100.0,
                "photosynthetic_evidence": True},
               {"bin": "ns1circ0001", "n_16S_plastid": 1, "plastid_lineage": OST,
                "plastid_novelty": "known_species", "plastid_best_identity": 99.8,
                "photosynthetic_evidence": True, "flags": "no_markers_found"}],
              [placement("bin.1:18S_x:1", "18S", 100.0, OST, "known_species", support=0.99),
               placement("bin.1:plas_x:1", "16S_plastid", 100.0, OST, "known_species"),
               placement("ns1circ0001:plas_x:1", "16S_plastid", 99.8, OST, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S"), locus("bin.1:plas_x:1", "bin.1", "16S_plastid"),
               locus("ns1circ0001:plas_x:1", "ns1circ0001", "16S_plastid")])
    state("SRR0000001", "done")

    # 2: a red alga at 95.5% 18S to Galdieria (provisional: new genus), rbcL 97% (new species):
    #    the conservative call is new_species_candidate. An MQ bin with a disagreement flag.
    write_job(cfg.results_dir / "SRR0000002",
              [qc("bin.1", "HQ", 92.0, 0.8), qc("bin.3", "MQ", 61.0, 4.0), qc("bin.4", "LQ", 20.0, 1.0)],
              [{"bin": "bin.1", "n_18S": 1, "n_rbcL": 1, "nuclear_lineage": CYAN,
                "nuclear_novelty": "new_genus_candidate", "nuclear_best_identity": 95.5,
                "plastid_lineage": CYAN, "plastid_novelty": "new_species_candidate",
                "plastid_best_identity": 97.0, "photosynthetic_evidence": True},
               {"bin": "bin.3", "n_18S": 1, "n_rbcL": 1, "nuclear_lineage": MANT,
                "nuclear_novelty": "new_genus_candidate", "nuclear_best_identity": 96.0,
                "plastid_lineage": CYAN, "plastid_novelty": "new_family_candidate",
                "plastid_best_identity": 89.0, "photosynthetic_evidence": True,
                "flags": "nuclear_plastid_disagree,18S_weak_tree_support"}],
              [placement("bin.1:18S_x:1", "18S", 95.5, CYAN, "new_genus_candidate", support=0.93),
               placement("bin.1:rbcL_x:1", "rbcL", 97.0, CYAN, "new_species_candidate"),
               placement("bin.3:18S_x:1", "18S", 96.0, MANT, "new_genus_candidate", support=0.4,
                         flags="weak_tree_support"),
               placement("bin.3:rbcL_x:1", "rbcL", 89.0, CYAN, "new_family_candidate")],
              [locus("bin.1:18S_x:1", "bin.1", "18S"), locus("bin.1:rbcL_x:1", "bin.1", "rbcL"),
               locus("bin.3:18S_x:1", "bin.3", "18S"), locus("bin.3:rbcL_x:1", "bin.3", "rbcL")])
    state("SRR0000002", "done", hours=3.0)

    # 3: a coral sample: the 18S says animal
    write_job(cfg.results_dir / "SRR0000003",
              [qc("bin.1", "MQ", 70.0, 3.0, alga="algal_lineage_no_plastid")],
              [{"bin": "bin.1", "n_18S": 1, "nuclear_lineage": CORAL, "nuclear_novelty": "new_species_candidate",
                "nuclear_best_identity": 98.0, "flags": "host_animal,no_plastid_marker"}],
              [placement("bin.1:18S_x:1", "18S", 98.0, CORAL, "new_species_candidate")],
              [locus("bin.1:18S_x:1", "bin.1", "18S")])
    state("SRR0000003", "done")

    # 4: failed at placement, so only the QC result exists, in scratch
    write_qc(cfg.work / "SRR0000004" / "qc" / "euk_qc" / "summary.tsv",
             [qc("bin.1", "MQ", 55.0, 2.0, lineage="Bacillariophyceae")])
    state("SRR0000004", "failed", failed="place")
    # co_pond_set: not started
    return cfg, store


PROVISIONAL = {"18S": (99.0, 97.0, 95.0, 92.0, 88.0), "16S_plastid": (99.5, 98.0, 96.0, 93.0, 90.0),
               "rbcL": (98.5, 95.0, 90.0, 87.0, 83.0)}


def cut(values):
    return dict(zip(("species", "genus", "family", "order", "class"), values))


def write_refs(refs: Path, **over):
    """meta.json of each reference set, as build-ref writes it. All are marked as
    built from a thresholds file, so the expected calls below hold whatever the
    package defaults are (folders built with the defaults follow the current
    defaults, which the calibration changed)."""
    for m, v in PROVISIONAL.items():
        meta = {"marker": m, "thresholds": cut(over.get(m, v)), "thresholds_source": "file"}
        (refs / m).mkdir(parents=True, exist_ok=True)
        (refs / m / "meta.json").write_text(json.dumps(meta))


def make_report(cfg, store, **kw):
    out = results.write_report(cfg, build_jobs(cfg), store, **kw)
    return out, json.loads((out / "pilot_report.json").read_text(encoding="utf-8"))


def by(rows, **keys):
    hit = [r for r in rows if all(str(r[k]) == str(v) for k, v in keys.items())]
    assert len(hit) == 1, (keys, hit)
    return hit[0]


# --------------------------------------------------------------------------- tests


def test_per_bin_rows(tmp):
    cfg, store = setup(tmp, novelty_needs_genome=False)   # marker rules alone; the genome rule: test_ani.py
    out, rep = make_report(cfg, store)
    bins = rep["bins"]
    b = by(bins, job="SRR0000001", bin="bin.1")
    assert (b["tier"], b["call"], b["kind"]) == ("HQ", "known_species", "nuclear_bin")
    assert b["nuclear_taxon"] == "Mamiellophyceae / Ostreococcus"
    assert b["matches_expected_genus"] == "yes" and b["novel_candidate"] == ""
    assert b["removed_pct"] == "10.0" and b["nuclear_mb"] == "25.00" and b["plastid_kb"] == "70.0"
    assert b["nuclear_tree_support"] == "0.99"
    assert by(bins, job="SRR0000001", bin="bin.2")["call"] == "rejected"
    circ = by(bins, job="SRR0000001", bin="ns1circ0001")
    assert circ["kind"] == "organelle_circle" and circ["call"] == "organelle:known_species"

    g = by(bins, job="SRR0000002", bin="bin.1")
    assert g["nuclear_novelty"] == "new_genus_candidate" and g["plastid_novelty"] == "new_species_candidate"
    assert g["novelty"] == "new_species_candidate" and g["novelty_basis"] == "18S+rbcL (conservative)"
    assert g["call"] == "new_species_candidate" and g["novel_candidate"] == "yes"
    assert g["plastid_marker"] == "rbcL" and g["class"] == "Bangiophyceae"
    assert g["matches_expected_genus"] == "yes"
    m = by(bins, job="SRR0000002", bin="bin.3")
    assert m["call"] == "new_genus_candidate" and "nuclear_plastid_disagree" in m["needs_review"]
    assert "18S_weak_tree_support" in m["needs_review"]
    assert by(bins, job="SRR0000002", bin="bin.4")["call"] == "unplaced"

    coral = by(bins, job="SRR0000003", bin="bin.1")
    assert coral["call"] == "host" and coral["novel_candidate"] == ""

    d = by(bins, job="SRR0000004", bin="bin.1")
    assert d["tier"] == "MQ" and d["call"] == "unplaced"

    assert (out / "pilot_bins.tsv").read_bytes().startswith(b"\xef\xbb\xbf")   # BOM for Excel
    with open(out / "pilot_bins.tsv", newline="", encoding="utf-8-sig") as fh:
        tsv = list(csv.DictReader(fh, delimiter="\t"))
    assert len(tsv) == len(bins) == 8
    assert list(tsv[0]) == results.BIN_COLUMNS


def test_per_sample_rows(tmp):
    cfg, store = setup(tmp, novelty_needs_genome=False)   # marker rules alone; the genome rule: test_ani.py
    out, rep = make_report(cfg, store)
    s = {r["job"]: r for r in rep["samples"]}
    assert list(s) == ["SRR0000001", "SRR0000002", "SRR0000003", "SRR0000004", "co_pond_set"]
    one = s["SRR0000001"]
    assert (one["HQ"], one["rejected"], one["organelle_circles"], one["algal_bins"]) == (1, 1, 1, 1)
    assert one["best_bin"] == "bin.1" and one["expected_genus_found"] == "yes"
    assert one["total_h"] == "2.00" and one["peak_ram_gb"] == 41.5 and one["outputs"] == "results"
    two = s["SRR0000002"]
    assert (two["HQ"], two["MQ"], two["LQ"], two["novel_candidates"]) == (1, 1, 1, 2)
    assert two["best_tier"] == "HQ" and two["best_call"] == "new_species_candidate"
    assert s["SRR0000003"]["expected_genus_found"] == "yes"   # found, but as a host
    four = s["SRR0000004"]
    assert (four["status"], four["failed_step"], four["outputs"], four["MQ"]) == ("failed", "place", "scratch", 1)
    assert four["expected_genus_found"] == "no"
    co = s["co_pond_set"]
    assert co["status"] == "pending" and co["checked"] == 0 and co["outputs"] == ""
    with open(out / "pilot_samples.tsv", newline="", encoding="utf-8-sig") as fh:
        assert len(list(csv.DictReader(fh, delimiter="\t"))) == 5


def test_rollup(tmp):
    cfg, store = setup(tmp, novelty_needs_genome=False)   # marker rules alone; the genome rule: test_ani.py
    out, rep = make_report(cfg, store)
    r = rep["rollup"]
    assert r["status"] == {"done": 3, "failed": 1, "pending": 1}
    assert r["failed_steps"] == {"place": 1}
    assert r["tiers"] == {"HQ": 2, "MQ": 3, "LQ": 1, "unscored": 0, "rejected": 1}
    calls = {c["call"]: c for c in r["calls"]}
    assert calls["known_species"]["HQ"] == 1
    assert calls["new_species_candidate"]["HQ"] == 1 and calls["new_genus_candidate"]["MQ"] == 1
    assert calls["host"]["MQ"] == 1 and calls["unplaced"]["MQ"] == 1
    assert [n["bin"] for n in r["novel"]] == ["bin.3", "bin.1"]   # deepest novelty first
    ctl = r["controls"]
    assert [c["job"] for c in ctl] == ["SRR0000001"] and ctl[0]["expected_genus_found"] == "yes"
    sl = {x["slice"]: x for x in r["by_slice"]}
    assert sl["A_coverage_ready"]["algal genomes"] == 2 and sl["A_coverage_ready"]["per done job"] == "1.00"
    assert r["hours_total"] == 9.0 and r["peak_ram_gb"] == 41.5
    md = (out / "pilot_report.md").read_text(encoding="utf-8")
    html = (out / "pilot_report.html").read_text(encoding="utf-8")
    for text in (md, html):
        assert "5 jobs: 3 done, 1 failed, 1 pending." in text
        assert "2 HQ+MQ bins are novelty candidates" in text
        assert "Positive controls" in text and "SRR0000001" in text
        assert "reference sets in" in text
    assert html.startswith("<!DOCTYPE html>") and "<script" not in html


def test_calibrated_thresholds_change_calls(tmp):
    """A thresholds file re-derives calls from identity without re-running placement."""
    th = tmp / "thresholds.json"
    th.write_text(json.dumps({"18S": {"species": 99.0, "genus": 95.0, "family": 93.0, "order": 90.0,
                                      "class": 85.0}}))
    cfg, store = setup(tmp, novelty_thresholds=str(th))
    _, rep = make_report(cfg, store)
    g = by(rep["bins"], job="SRR0000002", bin="bin.1")
    assert g["nuclear_novelty"] == "new_species_candidate"          # 95.5 now passes the genus line
    assert g["nuclear_novelty_recorded"] == "new_genus_candidate"
    assert g["novelty_source"] == "default"
    # markers the file leaves out keep algae_markers' defaults
    assert g["plastid_novelty"] == "new_species_candidate"
    assert rep["rollup"]["thresholds_source"] == str(th)
    # --thresholds on the command line wins over the config
    th2 = tmp / "strict.json"
    th2.write_text(json.dumps({"18S": {"species": 99.9, "genus": 99.5, "family": 99.0, "order": 98.0,
                                       "class": 97.0}}))
    _, rep = make_report(cfg, store, thresholds=th2)
    assert by(rep["bins"], job="SRR0000002", bin="bin.1")["nuclear_novelty"] == "new_class_or_deeper"


def fake_taxonomy_with_groups():
    """algae_markers.taxonomy as on the calibration branch: by_group per algal lineage."""
    sys.path.insert(0, str(MARKERS_SRC))
    try:
        import algae_markers.taxonomy as real
    finally:
        sys.path.remove(str(MARKERS_SRC))
    if hasattr(real, "thresholds_from_dict") and hasattr(real, "algal_group"):
        return real
    t = types.SimpleNamespace(**{k: getattr(real, k) for k in dir(real) if not k.startswith("__")})

    def thresholds_from_dict(d):
        return real.Thresholds.from_dict(d), {g: real.Thresholds.from_dict(v)
                                             for g, v in (d.get("by_group") or {}).items()}

    def algal_group(lineage):
        names = set(lineage)
        return "red_algae" if "Rhodophyta" in names else ("green_algae" if "Chlorophyta" in names else None)
    t.thresholds_from_dict, t.algal_group, t.DEFAULT_GROUP_THRESHOLDS = thresholds_from_dict, algal_group, {}
    return t


def test_group_thresholds(tmp):
    th = tmp / "thresholds.json"
    pooled = {"species": 99.0, "genus": 97.0, "family": 95.0, "order": 92.0, "class": 88.0}
    th.write_text(json.dumps({"18S": {**pooled, "by_group": {
        "red_algae": {"species": 98.0, "genus": 95.0, "family": 93.0, "order": 90.0, "class": 85.0}}}}))
    rules = results.NoveltyRules.load(th, fake_taxonomy_with_groups())
    assert rules.call("18S", 95.5, CYAN, "x") == ("new_species_candidate", "red_algae")
    assert rules.call("18S", 95.5, OST, "x") == ("new_genus_candidate", "default")
    assert rules.call("18S", None, OST, "no_reference_hit") == ("no_reference_hit", "recorded")
    sets = [(r["marker"], r["set"]) for r in rules.table()]
    assert ("18S", "red_algae") in sets and ("18S", "default") in sets


def test_bad_thresholds_file(tmp):
    tax = fake_taxonomy_with_groups()
    for text in ("not json", "[1, 2]", json.dumps({"28S": {}}), json.dumps({"18S": {"species": 99}})):
        p = tmp / "bad.json"
        p.write_text(text)
        with pytest.raises(ConfigError):
            results.NoveltyRules.load(p, tax)
    with pytest.raises(ConfigError):
        results.NoveltyRules.load(tmp / "missing.json", tax)
    with pytest.raises(ConfigError):
        results.NoveltyRules.load(tmp / "x.json", None)   # a file but no algae_markers to read it


def test_without_algae_markers_keeps_recorded_calls(tmp, monkeypatch):
    cfg, store = setup(tmp)
    monkeypatch.setattr(results, "_markers_taxonomy", lambda cfg=None: None)
    _, rep = make_report(cfg, store)
    g = by(rep["bins"], job="SRR0000002", bin="bin.1")
    assert g["nuclear_novelty"] == "new_genus_candidate" and g["novelty_source"] == "recorded"
    assert rep["rollup"]["thresholds_source"] == ""
    assert rep["rollup"]["thresholds"][0]["set"].startswith("as recorded at placement")


def test_markers_src_import_leaves_no_fake_behind(tmp):
    raw = base_config(tmp)   # markers_src points at the stand-in packages, which have no taxonomy
    cfg = config_from_dict(raw)
    assert results._markers_taxonomy(cfg) is None
    assert "algae_markers" not in sys.modules
    assert str(cfg.path("markers_src")) not in sys.path


def test_count_tiers_setting(tmp):
    cfg, store = setup(tmp, count_tiers=["HQ"], novelty_needs_genome=False)
    _, rep = make_report(cfg, store)
    assert [n["bin"] for n in rep["rollup"]["novel"]] == ["bin.1"]
    cfg.raw["report"]["count_tiers"] = ["XQ"]
    with pytest.raises(ConfigError):
        make_report(cfg, store)


def test_empty_pilot(tmp):
    raw = base_config(tmp)
    cfg = config_from_dict(raw)
    out, rep = make_report(cfg, StateStore(cfg.state_dir))
    assert rep["rollup"]["status"] == {"pending": 4}
    assert "None yet." in (out / "pilot_report.md").read_text(encoding="utf-8")


def test_report_refreshes_with_summary_and_never_breaks_it(tmp, monkeypatch):
    cfg, store = setup(tmp, after_each_job=True)
    write_summary(cfg, build_jobs(cfg), store)
    assert (cfg.data / "report" / "pilot_report.html").is_file()

    def boom(*a, **k):
        raise RuntimeError("bad input")
    monkeypatch.setattr(results, "write_report", boom)
    (cfg.data / "pilot_summary.tsv").unlink()
    write_summary(cfg, build_jobs(cfg), store)          # logs a warning, no exception
    assert (cfg.data / "pilot_summary.tsv").is_file()


def test_cli_report(tmp):
    from conftest import write_toml
    cfg, store = setup(tmp)
    toml = tmp / "pilot.toml"
    write_toml(toml, cfg.raw)
    out = tmp / "my report"
    r = subprocess.run([sys.executable, "-m", "pilot_runner", "report", "--config", str(toml), "--out", str(out),
                        "--slice", "A"], env=dict(os.environ, PYTHONPATH=SRC),
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    rep = json.loads((out / "pilot_report.json").read_text(encoding="utf-8"))
    assert [s["job"] for s in rep["samples"]] == ["SRR0000002", "SRR0000003"]
    bad = tmp / "bad.json"
    bad.write_text("{}")
    r = subprocess.run([sys.executable, "-m", "pilot_runner", "report", "--config", str(toml),
                        "--thresholds", str(bad)], env=dict(os.environ, PYTHONPATH=SRC),
                       capture_output=True, text=True)
    assert r.returncode == 2 and "novelty thresholds" in r.stderr


def test_placement_time_cutoffs_from_reference_sets(tmp):
    """With no thresholds file, the cut-offs the references were built with apply, not the
    package defaults: here an 18S set built with a calibrated genus line of 95."""
    cfg, store = setup(tmp)
    write_refs(Path(cfg.raw["place"]["refs"]), **{"18S": (99.0, 95.0, 93.0, 90.0, 85.0)})
    _, rep = make_report(cfg, store)
    g = by(rep["bins"], job="SRR0000002", bin="bin.1")
    assert g["nuclear_novelty"] == "new_species_candidate"
    assert by(rep["rollup"]["thresholds"], marker="18S")["genus"] == 95.0
    # no references at all: the recorded calls stand
    cfg.raw["place"]["refs"] = str(tmp / "nowhere")
    _, rep = make_report(cfg, store)
    g = by(rep["bins"], job="SRR0000002", bin="bin.1")
    assert (g["nuclear_novelty"], g["novelty_source"]) == ("new_genus_candidate", "recorded")


def test_rounding_at_a_cutoff_keeps_the_recorded_call(tmp):
    cfg, store = setup(tmp)
    root = cfg.results_dir / "SRR0000002"
    write_markers(root / "placement",
                  [{"bin": "bin.1", "n_18S": 1, "nuclear_lineage": CYAN, "nuclear_novelty": "new_genus_candidate",
                    "nuclear_best_identity": 97.0}],
                  [placement("bin.1:18S_x:1", "18S", 97.0, CYAN, "new_genus_candidate")],   # was 96.996
                  [locus("bin.1:18S_x:1", "bin.1", "18S")])
    _, rep = make_report(cfg, store)
    assert by(rep["bins"], job="SRR0000002", bin="bin.1")["nuclear_novelty"] == "new_genus_candidate"


def test_plastid_only_novelty_is_not_a_candidate(tmp):
    cfg, store = setup(tmp)
    root = cfg.results_dir / "SRR0000002"
    write_markers(root / "placement",
                  [{"bin": "bin.1", "n_rbcL": 1, "plastid_lineage": CYAN, "plastid_novelty": "new_genus_candidate",
                    "plastid_best_identity": 90.0, "photosynthetic_evidence": True}],
                  [placement("bin.1:rbcL_x:1", "rbcL", 90.0, CYAN, "new_genus_candidate")],
                  [locus("bin.1:rbcL_x:1", "bin.1", "rbcL")])
    _, rep = make_report(cfg, store)
    b = by(rep["bins"], job="SRR0000002", bin="bin.1")
    assert b["call"] == "new_genus_candidate" and b["novelty_basis"] == "rbcL only"
    assert b["novel_candidate"] == "" and "plastid_only_novelty" in b["needs_review"]
    assert b["algal"] == "yes"


def test_algal_genomes_need_evidence(tmp):
    cfg, store = setup(tmp)
    # an HQ bin with no markers, no plastid and an undetermined euk_qc call is not counted
    write_qc(cfg.results_dir / "SRR0000003" / "qc" / "euk_qc" / "summary.tsv",
             [qc("bin.1", "HQ", 95.0, 1.0, alga="undetermined", plastid_bp=0)])
    write_markers(cfg.results_dir / "SRR0000003" / "placement", [{"bin": "bin.1"}], [], [])
    _, rep = make_report(cfg, store)
    b = by(rep["bins"], job="SRR0000003", bin="bin.1")
    assert b["call"] == "unplaced" and b["algal"] == ""
    assert by(rep["samples"], job="SRR0000003")["algal_genomes"] == 0


def test_qc_flags_feed_review(tmp):
    cfg, store = setup(tmp)
    write_qc(cfg.results_dir / "SRR0000001" / "qc" / "euk_qc" / "summary.tsv",
             [qc("bin.1", "HQ", 96.1, 1.2, flags="may_hold_two_eukaryotes: duplicated markers | "
                 "chimera warning: 12% outside Chlorophyta at class")])
    _, rep = make_report(cfg, store)
    b = by(rep["bins"], job="SRR0000001", bin="bin.1")
    assert "may_hold_two_eukaryotes" in b["needs_review"] and "chimera warning" in b["needs_review"]


def test_job_being_redone_shows_scratch_not_old_archive(tmp):
    cfg, store = setup(tmp)
    # job 1 reset from qc and re-run in scratch: the new QC says MQ, the old archive HQ
    write_job(cfg.work / "SRR0000001", [qc("bin.1", "MQ", 70.0, 2.0)],
              [{"bin": "bin.1", "n_18S": 1, "nuclear_lineage": OST, "nuclear_novelty": "known_species",
                "nuclear_best_identity": 100.0}],
              [placement("bin.1:18S_x:1", "18S", 100.0, OST, "known_species")],
              [locus("bin.1:18S_x:1", "bin.1", "18S")], placement_dir="place/markers")
    store.reset_from("SRR0000001", "qc", "test")
    _, rep = make_report(cfg, store)
    s1 = by(rep["samples"], job="SRR0000001")
    assert (s1["outputs"], s1["MQ"], s1["HQ"]) == ("scratch", 1, 0)
    assert by(rep["bins"], job="SRR0000001", bin="bin.1")["call"] == "known_species"


def test_thresholds_file_edge_cases(tmp):
    tax = fake_taxonomy_with_groups()
    p = tmp / "t.json"
    p.write_bytes(b"\xef\xbb\xbf" + json.dumps({"18S": cut(PROVISIONAL["18S"])}).encode())   # Notepad BOM
    assert results.NoveltyRules.load(p, tax).default["18S"].genus == 97.0
    for bad in ({"18S": 5}, cut(PROVISIONAL["18S"])):
        p.write_text(json.dumps(bad))
        with pytest.raises(ConfigError):
            results.NoveltyRules.load(p, tax)


def test_real_import_through_markers_src_restores_sys_path(tmp):
    cfg, _ = setup(tmp)
    before = list(sys.path)
    tax = results._markers_taxonomy(cfg)
    assert tax is not None and hasattr(tax, "Thresholds")
    assert sys.path == before


def test_reference_sets_built_with_package_defaults(tmp):
    """thresholds_source 'package_default' means the current algae_markers defaults; an
    older meta.json without the key keeps custom values but follows the defaults when it
    stored the old rule of thumb."""
    # algae_markers is not installed in this package's CI: load it from the
    # repository, as the report does through [paths] markers_src.
    sys.path.insert(0, str(MARKERS_SRC))
    try:
        import algae_markers.taxonomy as tax
    finally:
        sys.path.remove(str(MARKERS_SRC))

    cfg, store = setup(tmp)
    refs = Path(cfg.raw["place"]["refs"])
    write_refs(refs)
    m18 = json.loads((refs / "18S" / "meta.json").read_text())
    m18["thresholds_source"] = "package_default"
    (refs / "18S" / "meta.json").write_text(json.dumps(m18))
    _, rep = make_report(cfg, store)
    assert by(rep["rollup"]["thresholds"], marker="18S", set="default")["genus"] == tax.DEFAULT_THRESHOLDS["18S"].genus

    # Older folders: no thresholds_source at all.
    for values, expected in ((PROVISIONAL["18S"], tax.DEFAULT_THRESHOLDS["18S"].genus),
                             ((99.0, 95.0, 93.0, 90.0, 85.0), 95.0)):
        (refs / "18S" / "meta.json").write_text(json.dumps({"marker": "18S", "thresholds": cut(values)}))
        _, rep = make_report(cfg, store)
        assert by(rep["rollup"]["thresholds"], marker="18S", set="default")["genus"] == expected


# --------------------------------------------------------------------------- host 18S vs the genome

FUNGUS = "Eukaryota;Obazoa;Opisthokonta;Fungi;Ascomycota;Pezizomycotina;Eurotiomycetes;Eurotiales;Eurotiales_X"


def write_ani_tsv(folder: Path, rows):
    """ani.tsv as genome_ani writes it (only the columns the report reads), without
    importing genome_ani, so these tests run where it is not checked out."""
    folder.mkdir(parents=True, exist_ok=True)
    cols = ["bin", "call", "ani", "af_query", "best_ref", "best_organism", "best_group", "flags"]
    with open(folder / "ani.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})


def red_alga_with_fungal_rdna(cfg, other_18s=True, alga="algal_lineage_no_plastid", tier="HQ"):
    """SRR29605939 ns1bin0000 in small: an HQ red alga whose primary 18S (the longest locus)
    is a fungal rDNA contig; its own three 18S copies hit Galdieria. No plastid marker."""
    root = cfg.results_dir / "SRR0000002"
    pls = [placement("bin.1:18S_x:4", "18S", 100.0, FUNGUS, "known_species")]
    loci = [locus("bin.1:18S_x:4", "bin.1", "18S")]
    if other_18s:
        pls += [placement(f"bin.1:18S_x:{i}", "18S", 99.9, CYAN, "known_species") for i in (1, 2, 3)]
        loci += [locus(f"bin.1:18S_x:{i}", "bin.1", "18S") for i in (1, 2, 3)]
    write_job(root, [qc("bin.1", tier, 88.9, 0.5, alga=alga, plastid_bp=0,
                        lineage="d__Eukaryota;p__Rhodophyta;c__Cyanidiophyceae")],
              [{"bin": "bin.1", "n_18S": len(loci), "nuclear_lineage": FUNGUS, "nuclear_novelty": "known_species",
                "nuclear_best_identity": 100.0,
                "flags": "multiple_18S_lineages,host_fungus,no_plastid_marker" if other_18s
                else "host_fungus,no_plastid_marker"}], pls, loci)
    write_ani_tsv(root / "ani", [{"bin": "bin.1", "call": "known_species", "ani": "99.34", "af_query": "99.9",
                                  "best_ref": "GCA_000341545.2", "best_organism": "Galdieria sulphuraria 074W",
                                  "best_group": "Rhodophyta"}])


def test_fungal_18s_does_not_override_an_algal_genome(tmp):
    cfg, store = setup(tmp)
    red_alga_with_fungal_rdna(cfg)
    _, rep = make_report(cfg, store)
    b = by(rep["bins"], job="SRR0000002", bin="bin.1")
    assert b["call"] == "known_species" and b["algal"] == "yes"
    assert b["novelty_basis"].startswith("genome ANI 99.34% to Galdieria sulphuraria")
    assert b["nuclear_taxon"] == "Bangiophyceae / Galdieria" and b["class"] == "Bangiophyceae"
    assert b["nuclear_identity"] == "99.9" and b["algal_group"] == "red_algae"
    assert b["matches_expected_genus"] == "yes"
    assert results.HOST_18S_OVERRULED in b["needs_review"]
    assert "host_fungus 18S set aside, genome ANI 99.34% to Galdieria sulphuraria 074W, 3 of 4 18S loci" \
        in b["flags"]
    s = by(rep["samples"], job="SRR0000002")
    assert s["best_call"] == "known_species" and s["best_taxon"] == "Bangiophyceae / Galdieria"
    assert s["algal_genomes"] >= 1 and s["expected_genus_found"] == "yes"


def test_genome_ani_alone_is_enough(tmp):
    cfg, store = setup(tmp)
    red_alga_with_fungal_rdna(cfg, other_18s=False)
    _, rep = make_report(cfg, store)
    b = by(rep["bins"], job="SRR0000002", bin="bin.1")
    assert b["call"] == "known_species" and b["nuclear_taxon"] == "" and b["nuclear_identity"] == ""
    assert results.HOST_18S_OVERRULED in b["needs_review"]
    assert by(rep["samples"], job="SRR0000002")["best_taxon"] == "d__Eukaryota;p__Rhodophyta;c__Cyanidiophyceae"


@pytest.mark.parametrize("alga,tier,call", [("not_algal", "HQ", "host"), ("undetermined", "MQ", "host"),
                                            ("algal_lineage_no_plastid", "rejected", "rejected")])
def test_host_veto_stands_without_an_algal_genome(tmp, alga, tier, call):
    cfg, store = setup(tmp)
    red_alga_with_fungal_rdna(cfg, alga=alga, tier=tier)
    _, rep = make_report(cfg, store)
    b = by(rep["bins"], job="SRR0000002", bin="bin.1")
    assert b["call"] == call and b["nuclear_taxon"].startswith("Ascomycota")
    assert results.HOST_18S_OVERRULED not in b["needs_review"]


def test_lone_host_18s_on_an_algal_vote_stays_host_but_is_flagged(tmp):
    # the coral sample: euk_qc's vote says alga, the only 18S says animal, no ANI, no plastid
    cfg, store = setup(tmp)
    _, rep = make_report(cfg, store)
    coral = by(rep["bins"], job="SRR0000003", bin="bin.1")
    assert coral["call"] == "host" and results.HOST_18S_UNCONFIRMED in coral["needs_review"]


def test_host_of_without_algae_markers():
    assert results._host_of(FUNGUS) == "fungus" and results._host_of(CORAL) == "animal"
    assert results._host_of(CYAN) == "" and results._host_of("") == ""
