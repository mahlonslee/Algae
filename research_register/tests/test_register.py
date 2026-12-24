import csv

import pytest

from research_register import Register, seed_from_pilot
from research_register.cli import main

BINS = (
    "job\tbin\tkind\ttier\tcompleteness\tnovelty\tani_call\tani_ref\tcall\tneeds_review\tplastid_taxon\tplastid_identity\n"
    "S1\tb1\tnuclear_bin\tHQ\t90\tknown_species\tknown_species\tGCF_1\tknown_species\t\t\t\n"
    "S1\tb2\torganelle_fragment\t\t\tnew_family_candidate\t\t\torganelle:new_family_candidate\t\tEuglena\t85.63\n"
    "S1\tb3\tnuclear_bin\trejected\t\t\t\t\trejected\t\t\t\n"
    "S2\tb1\tnuclear_bin\tMQ\t70\t\tno_close_genome\t\tknown_species\t\t\t\n"
)


@pytest.fixture
def reg(tmp_path):
    return Register(tmp_path / "reg")


def write_bins(tmp_path):
    p = tmp_path / "pilot_bins.tsv"
    p.write_text("\ufeff" + BINS, encoding="utf-8")
    return p


def test_seed_selects_and_maps(reg, tmp_path):
    n = seed_from_pilot(reg, write_bins(tmp_path), "run1")
    assert n == 3  # rejected bin with no call is skipped
    v = {(r["job"], r["bin"]): r["verdict"] for r in reg.rebuild_verdicts()}
    assert v[("S1", "b1")] == "known_species"
    assert v[("S1", "b2")] == "candidate_new_genus_or_deeper"
    assert v[("S2", "b1")] == "known_species_no_genome"


def test_seed_is_idempotent(reg, tmp_path):
    p = write_bins(tmp_path)
    seed_from_pilot(reg, p, "run1")
    assert seed_from_pilot(reg, p, "run1") == 0
    assert len(reg.entries()) == 3
    assert seed_from_pilot(reg, p, "run2") == 3  # a new run is new evidence


def test_verdict_change_keeps_history(reg, tmp_path):
    seed_from_pilot(reg, write_bins(tmp_path), "run1")
    reg.add(job="S1", bin="b2", source="mgdb", method="seq_search", query_id="abc123#456",
            target="env protein", value="99.1", seq_type="aa", aln_len="456", result="RpoB 99.1% over 456 aa",
            verdict_after="previously_observed_unnamed", reason="close environmental match")
    h = reg.history("S1", "b2")
    assert [e["verdict_after"] for e in h] == ["candidate_new_genus_or_deeper", "previously_observed_unnamed"]
    cur = [r for r in reg.rebuild_verdicts() if r["bin"] == "b2"][0]
    assert cur["verdict"] == "previously_observed_unnamed" and cur["n_entries"] == 2
    # evidence without a verdict does not reset the verdict
    reg.add(job="S1", bin="b2", source="literature", result="E. mutabilis reported from acid springs")
    cur = [r for r in reg.rebuild_verdicts() if r["bin"] == "b2"][0]
    assert cur["verdict"] == "previously_observed_unnamed" and cur["n_entries"] == 3


def test_reseed_keeps_reviewed_verdict(reg, tmp_path):
    p = write_bins(tmp_path)
    seed_from_pilot(reg, p, "run1")
    reg.add(job="S1", bin="b2", source="organelle_ani", verdict_after="known_species", reason="plastid ANI 99%")
    seed_from_pilot(reg, p, "run2")
    v = {(r["job"], r["bin"]): r["verdict"] for r in reg.rebuild_verdicts()}
    assert v[("S1", "b2")] == "known_species"
    assert reg.history("S1", "b2")[-1]["verdict_after"] == ""
    assert v[("S1", "b1")] == "known_species"  # unreviewed bins follow the new run


def test_validation(reg):
    with pytest.raises(ValueError):
        reg.add(job="S", bin="b", source="nope")
    with pytest.raises(ValueError):
        reg.add(job="S", bin="b", source="manual", verdict_after="new_kingdom", reason="x")
    with pytest.raises(ValueError):
        reg.add(job="S", bin="b", source="manual", verdict_after="unresolved", reason="")
    with pytest.raises(ValueError):
        reg.add(job="S 1", bin="b", source="manual")


def test_tabs_newlines_folded(reg):
    reg.add(job="S", bin="b", source="manual", result="a\tb\nc")
    assert reg.entries()[0]["result"] == "a b c"


def test_seen_and_freeze(reg):
    raw = reg.freeze_raw("mgdb", "S", "b", {"hits": [1, 2]}, "abc#10")
    assert (reg.root / raw).exists() and raw.startswith("raw/mgdb/")
    assert reg.freeze_raw("mgdb", "S", "b", {"hits": [1, 2]}, "abc#10") == raw
    reg.add(job="S", bin="b", source="mgdb", method="protein_get", query_id="abc#10", raw_path=raw)
    assert len(reg.seen("abc#10")) == 1
    assert reg.seen("abc#10", "seq_search") == []
    assert reg.seen("zzz") == []


def test_cli_roundtrip(tmp_path, capsys):
    root = str(tmp_path / "reg")
    rawf = tmp_path / "hits.json"
    rawf.write_text('{"hits": []}', encoding="utf-8")
    assert main(["--root", root, "add", "--job", "S", "--bin", "b", "--source", "mgdb",
                 "--method", "seq_search", "--query-id", "q#1", "--raw-json", str(rawf),
                 "--verdict", "unresolved", "--reason", "no hits is not novelty"]) == 0
    assert main(["--root", root, "seen", "q#1"]) == 0
    assert main(["--root", root, "seen", "q#2"]) == 1
    assert main(["--root", root, "add", "--job", "S", "--bin", "b", "--source", "manual",
                 "--verdict", "unresolved"]) == 2  # verdict without reason
    capsys.readouterr()
    assert main(["--root", root, "show", "--job", "S", "--bin", "b"]) == 0
    out = capsys.readouterr().out
    assert "query=q#1" in out and "no hits is not novelty" in out
    with open(tmp_path / "reg" / "evidence.tsv", encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert rows[0]["raw_path"].startswith("raw/mgdb/")


def test_identity_needs_seq_type(reg):
    with pytest.raises(ValueError):
        reg.add(job="S", bin="b", source="mgdb", value="99")
    reg.add(job="S", bin="b", source="mgdb", value="99", seq_type="aa", aln_len="456", qcov="38", scov="40",
            independence_key="S/b/plastid")
    e = reg.entries()[0]
    assert (e["aln_len"], e["qcov"], e["independence_key"]) == ("456", "38", "S/b/plastid")


def test_migrates_old_header(reg):
    from research_register.register import EVIDENCE_FIELDS
    old = EVIDENCE_FIELDS[:14]
    reg.root.mkdir(parents=True)
    reg.evidence_path.write_text("\t".join(old) + "\n" + "\t".join(
        ["E000001", "2026-12-18T00:00:00Z", "S", "b", "manual", "", "", "", "x", "", "unresolved", "r", "", ""]) + "\n",
        encoding="utf-8")
    reg.add(job="S", bin="b", source="manual", result="y")
    rows = reg.entries()
    assert [r["result"] for r in rows] == ["x", "y"] and rows[0]["aln_len"] == ""
    assert list(reg.root.glob("evidence.tsv.bak-*"))


def test_labels_grades():
    from research_register.labels import label_for
    pipe = lambda res, reason="": [{"source": "pipeline", "result": res, "reason": reason}]
    g = label_for("known_species", pipe("novelty_basis=genome ANI 99.4% to X y; nuclear_taxon=A / B; ani=99.4; ani_af=100; ani_organism=X y"))
    assert g["evidence_grade"] == "E2" and "E3 gates" in g["basis"]
    assert label_for("known_species", pipe("novelty_basis=genome ANI 99%; ani_organism=X y", "needs_review: ani_two_species_at_95"))["evidence_grade"] == "E2"
    assert label_for("known_species", pipe("novelty_basis=rbcL only; plastid_taxon=C"))["evidence_grade"] == "E2"
    assert label_for("previously_observed_unnamed", pipe("plastid_taxon=C"))["reference_observation_status"] == "PREVIOUSLY_OBSERVED_UNNAMED"
    assert label_for("unresolved", pipe("plastid_taxon=C"))["evidence_grade"] == "E1"
    assert label_for("unresolved", [])["evidence_grade"] == "E0"
    assert label_for("artefact", [])["material_status"] == "ARTEFACT"
    assert all(label_for(v, pipe("novelty_basis=genome ANI; ani_organism=X"))["evidence_grade"] != "E4" for v in ("known_species", "known_species_no_genome"))
    m = label_for("known_species", pipe("kind=organelle_fragment; novelty_basis=rbcL only; plastid_taxon=Mediophyceae; plastid_identity=99.1"))
    assert m["assigned_species"] == "" and m["reference_match_only"] == "TRUE" and m["identity_pct"] == "99.1"
    assert m["species_assignment_status"] == "SPECIES_UNRESOLVED" and "candidate" not in m["display_name"].lower()
    assert m["display_name"] == "Unresolved Mediophyceae organelle"
    g = label_for("known_species", pipe("kind=nuclear_bin; novelty_basis=genome ANI 99%; nuclear_taxon=A / B; ani=99.4; ani_organism=X y"))
    assert g["closest_named_reference"] == "X y" and g["assigned_species"] == "" and g["substatus"] == "E2_GENOME_GATES_PENDING"


# ---- review round 8 fixes -------------------------------------------------------------------
def _pipe(res, reason=""):
    return [{"source": "pipeline", "result": res, "reason": reason}]


def test_genome_gates_computed_from_values():
    from research_register.labels import label_for
    ok = label_for("known_species", _pipe("nuclear_taxon=A / B; ani=99.4; ani_af=91; ani_organism=X y"))
    assert "ANI >= 96 met" in ok["basis"] and "query AF >= 80 met" in ok["basis"]
    assert ok["species_assignment_status"] == "SPECIES_UNRESOLVED"
    assert ok["reference_observation_status"] == "PREVIOUSLY_OBSERVED_NAMED"
    low = label_for("known_species", _pipe("ani=95.2; ani_af=60; ani_organism=X y"))
    assert "ANI >= 96 not met" in low["basis"] and "query AF >= 80 not met" in low["basis"]
    noaf = label_for("known_species", _pipe("ani=97; ani_organism=X y"))
    assert "query AF >= 80 not checked" in noaf["basis"] and "ANI >= 96 met" in noaf["basis"]
    assert noaf["species_assignment_status"] == "SPECIES_UNRESOLVED"


def test_genome_needs_numeric_ani_and_organism():
    from research_register.labels import label_for
    for res in ("novelty_basis=genome ANI 99%; ani_organism=X y", "novelty_basis=genome ANI; ani=n/a; ani_organism=X y",
                "ani=99; novelty_basis=genome ANI 99%", "ani=nan; ani_organism=X y"):
        lab = label_for("known_species", _pipe(res))
        assert lab["substatus"] == "E2_REFERENCE_MATCH_ONLY", res
        assert lab["closest_named_reference"] == "" and lab["identity_pct"] == ""


def test_conflict_is_an_exact_token():
    from research_register.labels import label_for, has_conflict
    assert has_conflict("pipeline first assessment; needs_review: ani_two_species_at_95")
    assert has_conflict("needs_review: 16S_plastid_partial_query; ani_two_species_at_95")
    for text in ("no conflict found", "needs_review: no conflict found", "ani_two_species_at_95 mentioned without needs_review",
                 "needs_review: ani_two_species_at_950"):
        assert not has_conflict(text), text
    res = "ani=99.4; ani_af=95; ani_organism=X y; nuclear_taxon=A / B"
    assert label_for("known_species", _pipe(res, "no conflict found"))["substatus"] == "E2_GENOME_GATES_PENDING"
    assert label_for("known_species", _pipe(res, "needs_review: ani_two_species_at_95"))["substatus"] == "E2_REFERENCE_MATCH_ONLY"


def test_e3_e4_never_assigned():
    import itertools
    from research_register import labels
    from research_register.labels import label_for
    assert labels.E3_ENABLED is False
    from research_register.register import VERDICTS
    genome = "kind=nuclear_bin; ani=99.9; ani_af=100; ani_organism=X y; nuclear_taxon=A / B; novelty_basis=genome ANI 99.9%"
    marker = "kind=organelle_fragment; plastid_taxon=C; plastid_identity=100"
    for verdict, with_genome, conflict, marker_only in itertools.product(VERDICTS, (True, False), (True, False), (True, False)):
        res = marker if marker_only else (genome if with_genome else "nuclear_taxon=A / B")
        hist = _pipe(res, "needs_review: ani_two_species_at_95" if conflict else "")
        lab = label_for(verdict, hist)
        assert lab["evidence_grade"] not in ("E3", "E4"), (verdict, with_genome, conflict, marker_only)
        assert lab["assigned_species"] == "" and lab["species_assignment_status"] != "PROBABLE_NAMED_SPECIES"


def test_label_values_are_in_allowed_sets():
    import itertools
    from research_register.labels import label_for, SPECIES_STATUSES, REFERENCE_STATUSES
    from research_register.register import VERDICTS
    for verdict, res, reason in itertools.product(
            VERDICTS, ("", "nuclear_taxon=A", "ani=99; ani_organism=X y", "plastid_taxon=C; plastid_identity=99"),
            ("", "needs_review: ani_two_species_at_95")):
        lab = label_for(verdict, _pipe(res, reason) if res else [])
        assert lab["species_assignment_status"] in SPECIES_STATUSES
        assert lab["reference_observation_status"] in REFERENCE_STATUSES


def test_reference_match_only_consistent_with_no_assignment():
    from research_register.labels import label_for
    g = label_for("known_species", _pipe("ani=99.4; ani_af=95; ani_organism=X y; nuclear_taxon=A / B"))
    assert g["assigned_species"] == "" and g["reference_match_only"] == "TRUE"
    m = label_for("known_species", _pipe("plastid_taxon=C; plastid_identity=99.1"))
    assert m["reference_match_only"] == "TRUE"
    assert label_for("unresolved", _pipe("nuclear_taxon=A"))["reference_match_only"] == ""  # no reference reported
    assert label_for("artefact", [])["reference_match_only"] == ""


def test_genome_conflict_reports_no_genome_fields():
    from research_register.labels import label_for
    res = "kind=nuclear_bin; ani=99.4; ani_af=95; ani_organism=Xus yus; nuclear_taxon=Bacillariophyta / Navicula"
    c = label_for("known_species", _pipe(res, "needs_review: ani_two_species_at_95"))
    assert c["substatus"] == "E2_REFERENCE_MATCH_ONLY"
    assert c["closest_named_reference"] == "" and c["identity_pct"] == "" and c["reference_evidence"] == ""
    assert c["display_name"] == "Unresolved Bacillariophyta nuclear genome bin"  # placement, not "Xus-like"
    assert c["n_named_species_tied_best"].startswith("2 or more")
    n = label_for("known_species", _pipe(res))
    assert n["closest_named_reference"] == "Xus yus" and n["display_name"] == "Unresolved Xus-like nuclear genome bin"
    # a genome-ANI row under a non-known verdict does not report genome fields either
    u = label_for("unresolved", _pipe(res))
    assert u["closest_named_reference"] == "" and u["display_name"] == "Unresolved Bacillariophyta nuclear genome bin"


def test_entry_id_after_gap(reg):
    from research_register.register import EVIDENCE_FIELDS
    reg.root.mkdir(parents=True)
    rows = ["\t".join(EVIDENCE_FIELDS)]
    for eid in ("E000001", "E000007"):
        rows.append("\t".join([eid, "2026-12-18T00:00:00Z", "S", "b", "manual"] + [""] * (len(EVIDENCE_FIELDS) - 5)))
    reg.evidence_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    assert reg.add(job="S", bin="b", source="manual")["entry_id"] == "E000008"  # not E000003
    assert reg.add(job="S", bin="b", source="manual")["entry_id"] == "E000009"
    assert not reg.lock_path.exists()


def test_lock_blocks_then_times_out(reg):
    reg.root.mkdir(parents=True)
    reg.lock_path.write_text("held", encoding="utf-8")
    reg.lock_timeout = 0.2
    with pytest.raises(TimeoutError):
        reg.add(job="S", bin="b", source="manual")
    assert reg.entries() == [] and reg.lock_path.exists()  # a foreign lock is left alone


def test_source_precedence(reg):
    def verdict():
        return [r for r in reg.rebuild_verdicts() if r["bin"] == "b"][0]["verdict"]
    reg.add(job="S", bin="b", source="pipeline", verdict_after="known_species", reason="p")
    reg.add(job="S", bin="b", source="mgdb", seq_type="aa", value="99", verdict_after="candidate_new_species", reason="m")
    assert verdict() == "candidate_new_species"  # higher source replaces
    reg.add(job="S", bin="b", source="batch_review", verdict_after="artefact", reason="reviewed")
    assert verdict() == "artefact"
    reg.add(job="S", bin="b", source="pipeline", verdict_after="known_species", reason="re-run")
    reg.add(job="S", bin="b", source="mgdb", seq_type="aa", value="98", verdict_after="unresolved", reason="m2")
    assert verdict() == "artefact"  # lower precedence cannot overwrite a review
    reg.add(job="S", bin="b", source="literature", verdict_after="known_species", reason="paper")
    assert verdict() == "known_species"
    reg.add(job="S", bin="b", source="batch_review", verdict_after="artefact", reason="again")
    assert verdict() == "known_species"
    reg.add(job="S", bin="b", source="manual", verdict_after="not_algal", reason="human")
    reg.add(job="S", bin="b", source="manual", verdict_after="unresolved", reason="human again")
    assert verdict() == "unresolved"  # equal precedence: latest wins
    assert len(reg.history("S", "b")) == 9  # nothing is deleted


def test_artefact_through_precedence_and_labels(reg):
    from research_register.labels import write_labels
    reg.add(job="S", bin="b", source="batch_review", verdict_after="artefact", reason="mitochondrion of a known species")
    reg.add(job="S", bin="b", source="pipeline", verdict_after="known_species", reason="pipeline re-run")
    lab = write_labels(reg)[0]
    assert lab["verdict"] == "artefact" and lab["material_status"] == "ARTEFACT" and lab["evidence_grade"] == "-"


def test_seed_unmapped_call_says_so(reg, tmp_path):
    p = tmp_path / "b.tsv"
    p.write_text("job\tbin\tkind\ttier\tnovelty\tani_call\tcall\nS\tb9\tnuclear_bin\tMQ\t\tnew_species\tunplaced\n", encoding="utf-8")
    seed_from_pilot(reg, p, "r")
    e = reg.entries()[0]
    assert e["verdict_after"] == "unresolved" and "no verdict mapping" in e["reason"]


def test_migration_failure_keeps_original(reg, monkeypatch):
    from research_register import register as R
    old = R.EVIDENCE_FIELDS[:14]
    reg.root.mkdir(parents=True)
    text = "\t".join(old) + "\n" + "\t".join(["E000001", "2026-12-18T00:00:00Z", "S", "b", "manual", "", "", "", "x", "", "", "", "", ""]) + "\n"
    reg.evidence_path.write_text(text, encoding="utf-8")

    def boom(*a, **k):
        raise OSError("simulated crash")
    monkeypatch.setattr(R.os, "replace", boom)
    with pytest.raises(OSError):
        reg.add(job="S", bin="b", source="manual", result="y")
    assert reg.evidence_path.read_text(encoding="utf-8") == text  # original untouched
    baks = list(reg.root.glob("evidence.tsv.bak-*"))
    assert len(baks) == 1 and baks[0].read_text(encoding="utf-8") == text
    monkeypatch.undo()
    reg.add(job="S", bin="b", source="manual", result="y")  # a retry works and keeps both backups
    assert [r["result"] for r in reg.entries()] == ["x", "y"]
    assert len(list(reg.root.glob("evidence.tsv.bak-*"))) == 2


def test_rejected_bin_is_not_seeded_as_a_candidate(reg, tmp_path):
    p = tmp_path / "b.tsv"
    p.write_text("job\tbin\tkind\ttier\tnovelty\tcall\tani_call\n"
                 "S1\tb1\tnuclear_bin\trejected\tnew_species_candidate\trejected\t\n", encoding="utf-8")
    seed_from_pilot(reg, p, "run1")
    assert reg.rebuild_verdicts()[0]["verdict"] == "unresolved"


def test_add_after_a_line_without_line_end(reg):
    reg.add(job="S", bin="b1", source="manual", verdict_after="not_algal", reason="first")
    reg.evidence_path.write_bytes(reg.evidence_path.read_bytes().rstrip(b"\r\n"))
    reg.add(job="S", bin="b2", source="manual", verdict_after="artefact", reason="second")
    assert [(e["bin"], e["verdict_after"]) for e in reg.entries()] == [("b1", "not_algal"), ("b2", "artefact")]


def test_rebuild_waits_for_a_writer(reg):
    reg.add(job="S", bin="b", source="manual", verdict_after="artefact", reason="x")
    reg.lock_timeout = 0.2
    with reg._lock():
        with pytest.raises(TimeoutError):
            reg.rebuild_verdicts()
    assert reg.rebuild_verdicts()[0]["verdict"] == "artefact"


def test_raw_file_name_is_safe(reg):
    raw = reg.freeze_raw("mgdb", "../../S", "co:b|1", {"hits": []}, "q")
    assert raw.startswith("raw/mgdb/") and raw.count("/") == 2 and ":" not in raw and "|" not in raw
    assert (reg.root / raw).is_file()


def test_cut_off_raw_write_is_not_kept(reg, monkeypatch):
    from pathlib import Path
    real = Path.write_text

    def cut(self, text, **kw):
        real(self, text[:3], **kw)
        raise OSError("disk full")
    monkeypatch.setattr(Path, "write_text", cut)
    with pytest.raises(OSError):
        reg.freeze_raw("mgdb", "S", "b", {"hits": [1]}, "q")
    monkeypatch.setattr(Path, "write_text", real)
    raw = reg.freeze_raw("mgdb", "S", "b", {"hits": [1]}, "q")
    assert "hits" in (reg.root / raw).read_text(encoding="utf-8")


def test_labels_use_the_latest_pipeline_run(reg):
    from research_register.labels import label_for
    reg.add(job="S", bin="b", source="pipeline", method="pilot:run1", verdict_after="candidate_new_species",
            result="kind=nuclear_bin; nuclear_taxon=Chlorella", reason="r")
    reg.add(job="S", bin="b", source="pipeline", method="pilot:run2", verdict_after="known_species", target="GCA_9",
            result="kind=nuclear_bin; nuclear_taxon=Bathycoccus; ani=99.1; ani_af=80; ani_organism=Bathycoccus prasinos",
            reason="r")
    lab = label_for(reg.rebuild_verdicts()[0]["verdict"], reg.history("S", "b"))
    assert lab["taxonomic_placement"] == "Bathycoccus" and lab["reference_accession"] == "GCA_9"
