"""Low identities that are not new lineages: chimeras and too-short references."""

from __future__ import annotations

import random

import pytest

from algae_markers.mosaic import MATCH, MISMATCH, UNKNOWN, judge, match_vector, windows
from algae_markers.place import PlaceParams, place_markers
from algae_markers.refdb import build_refset, iter_pr2
from algae_markers.taxonomy import normalise_lineage
from algae_markers.tools import Toolbox
from synth import DATA, markers

TOOLS = Toolbox()
needs_blast = pytest.mark.skipif(not TOOLS.available("blastn", "makeblastdb"), reason="BLAST+ is needed")
GENUS = {"a": ("A",), "b": ("B",), "c": ("C",)}


def _vec(rng, n, identity):
    return [MATCH if rng.random() < identity else MISMATCH for _ in range(n)]


def test_windows_cover_the_whole_query():
    w = windows("A" * 1000)
    assert [s for s, _ in w] == [0, 150, 300, 450, 600, 700]
    assert all(len(x) == 300 for _, x in w)
    assert windows("ACGT") == [(0, "ACGT")]


def test_match_vector_gaps_and_record_ends():
    # query bases 3..8 align (one of them against a gap); the record starts there and runs on after
    v = match_vector(12, [(3, 8, 1, 5, "ACGTAC", "ACG-AT")], ref_len=500)
    assert v == [UNKNOWN] * 2 + [MATCH] * 3 + [MISMATCH, MATCH, MISMATCH] + [MISMATCH] * 4
    # the same alignment reaching the end of a short record
    assert match_vector(12, [(3, 8, 1, 5, "ACGTAC", "ACG-AT")], ref_len=5)[8:] == [UNKNOWN] * 4


def test_judge_finds_the_join_of_two_parents():
    rng = random.Random(1)
    a = _vec(rng, 500, 1.0) + _vec(rng, 500, 0.85)
    b = _vec(rng, 500, 0.85) + _vec(rng, 500, 1.0)
    r = judge({"a": a, "b": b}, GENUS, "a")
    assert r.chimera and (r.left_ref, r.right_ref) == ("a", "b")
    assert abs(r.breakpoint - 500) <= 20


def test_judge_leaves_an_even_divergence_alone():
    rng = random.Random(2)
    r = judge({k: _vec(rng, 1500, 0.9) for k in GENUS}, GENUS, "a")
    assert not r.chimera and not r.partial_ref


def test_judge_ignores_two_parents_of_one_genus():
    rng = random.Random(1)
    a = _vec(rng, 500, 1.0) + _vec(rng, 500, 0.85)
    b = _vec(rng, 500, 0.85) + _vec(rng, 500, 1.0)
    assert not judge({"a": a, "b": b}, {"a": ("A",), "b": ("A",)}, "a").chimera


def test_judge_reports_a_closer_but_short_reference_and_not_a_chimera():
    """Sweep case: Micromonas rbcL at 100% over 922 bp of a partial record,
    called a new genus next to Ostreococcus at 89% over the full gene."""
    rng = random.Random(3)
    full = _vec(rng, 1425, 0.89)
    short = [UNKNOWN] * 250 + [MATCH] * 922 + [UNKNOWN] * 253
    r = judge({"a": full, "b": short}, GENUS, "a")
    assert r.partial_ref == "b" and r.partial_identity == 100.0 and r.partial_length == 922
    assert not r.chimera


@pytest.fixture(scope="module")
def ref(tmp_path_factory):
    folder = tmp_path_factory.mktemp("mosaic refs") / "18S"
    return build_refset(folder, "18S", iter_pr2(DATA / "pr2_mini.fasta.gz", "18S"), TOOLS, "pr2_mini",
                        min_length=1200, align_backbone=False, log=lambda *_: None)


@needs_blast
def test_a_real_18s_chimera_is_flagged_and_its_parents_are_not(ref, tmp_path):
    m = markers()
    o, n = m["Ostreococcus_tauri_18S"], m["Nannochloropsis_oceanica_18S"]
    queries = {"chimera": o[:850] + n[850:], "ostreococcus": o, "nannochloropsis": n}
    pls = {p.locus_id: p for p in place_markers(queries, ref, TOOLS, PlaceParams(tree="none"), tmp_path / "w")}
    ch = pls["chimera"]
    assert ch.novelty != "known_species" and "possible_chimera" in ch.flags
    assert [ref.taxonomy[r][4] for r in ch.chimera_parents] == ["Mamiellophyceae", "Eustigmatophyceae"]
    assert abs(ch.chimera_breakpoint - 850) < 60
    assert not pls["ostreococcus"].flags and "possible_chimera" not in pls["nannochloropsis"].flags
    off = place_markers({"chimera": queries["chimera"]}, ref, TOOLS,
                        PlaceParams(tree="none", check_mosaics=False), tmp_path / "w2")
    assert "possible_chimera" not in off[0].flags


@needs_blast
def test_an_evenly_diverged_sequence_is_not_flagged(ref, tmp_path):
    rng = random.Random(5)
    s = "".join(c if rng.random() > 0.08 else rng.choice("ACGT".replace(c, ""))
                for c in markers()["Ostreococcus_tauri_18S"])
    pl = place_markers({"q": s}, ref, TOOLS, PlaceParams(tree="none"), tmp_path / "w")[0]
    assert pl.novelty != "known_species"
    assert "possible_chimera" not in pl.flags and "closer_partial_reference" not in pl.flags


@needs_blast
def test_a_short_reference_of_the_right_species_is_reported(tmp_path):
    o = markers()["Ostreococcus_tauri_18S"]
    rng = random.Random(6)
    far = "".join(c if rng.random() > 0.1 else rng.choice("ACGT".replace(c, "")) for c in o)
    lin = lambda g: normalise_lineage(["Eukaryota", "Archaeplastida", "Chlorophyta", "", "Mamiellophyceae",  # noqa: E731
                                       "Mamiellales", "F", g, g + "_x"])
    ref = build_refset(tmp_path / "18S", "18S", [("full", far, lin("Far")), ("short", o[400:1100], lin("Right"))],
                       TOOLS, "test", align_backbone=False, log=lambda *_: None)
    pl = place_markers({"q": o}, ref, TOOLS, PlaceParams(tree="none"), tmp_path / "w")[0]
    assert pl.best_ref == "full" and pl.novelty != "known_species"
    assert "closer_partial_reference" in pl.flags and pl.closer_partial_ref == "short"
    assert "possible_chimera" not in pl.flags
