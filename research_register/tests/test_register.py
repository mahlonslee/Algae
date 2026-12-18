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
    assert m["species_assignment_status"] == "UNRESOLVED" and "candidate" not in m["display_name"].lower()
    assert m["display_name"] == "Unresolved Mediophyceae organelle"
    g = label_for("known_species", pipe("kind=nuclear_bin; novelty_basis=genome ANI 99%; nuclear_taxon=A / B; ani=99.4; ani_organism=X y"))
    assert g["closest_named_reference"] == "X y" and g["assigned_species"] == "" and g["substatus"] == "E2_GENOME_GATES_PENDING"
