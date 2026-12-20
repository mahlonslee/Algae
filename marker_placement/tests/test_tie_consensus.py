"""Best-hit naming when a few references in the tie window disagree.

The case that prompted this: Phaeodactylum tricornutum's 18S hits 43
P. tricornutum records in PR2 5.1.0 at 99.9 to 100%, but also its old name
Nitzschia closterium f. minutissima (100%) and three Cymbella/Cocconeis
records (99.93%). With a strict LCA the name stopped at Gyrista."""

from __future__ import annotations

from algae_markers.place import Hit, PlaceParams, Placement, classify
from algae_markers.refdb import RefSet
from algae_markers.taxonomy import DEFAULT_THRESHOLDS, Thresholds, lineage_from_str, majority_lineage

DIATOMS = Thresholds(species=98.3, genus=96.1, family=94.0, order=92.2, klass=90.3)   # calibration/thresholds.json

PT = lineage_from_str("Eukaryota;TSAR;Stramenopiles;Gyrista;Diatomeae_X;Diatomeae_XX;Phaeodactylaceae;"
                      "Phaeodactylum;Phaeodactylum_tricornutum")
NITZ = lineage_from_str("Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae;Bacillariales;Bacillariaceae;"
                        "Nitzschia;Nitzschia_closterium_f._minutissima")
COCC = lineage_from_str("Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae;Achnanthales;Cocconeidaceae;"
                        "Cocconeis;Cocconeis_distans")
CYMB = lineage_from_str("Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae;Cymbellales;Cymbellaceae;"
                        "Cymbella;Cymbella_aculeata")
NAVI = lineage_from_str("Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae;Naviculales;Naviculaceae;"
                        "Navicula;Navicula_sp1")


def _ref(tmp_path, taxonomy):
    return RefSet(marker="18S", folder=tmp_path, taxonomy=taxonomy, thresholds=DEFAULT_THRESHOLDS["18S"],
                  group_thresholds={"diatoms": DIATOMS})


def _phaeodactylum_hits():
    tax, hits = {}, []
    for i in range(43):
        tax[f"pt{i}"] = PT
        hits.append(Hit(f"pt{i}", 100.0 if i < 29 else 99.928, 1381, 1.0, 2500.0))
    for rid, lin, pid in (("nitz", NITZ, 100.0), ("cocc", COCC, 99.928), ("cym1", CYMB, 99.928),
                          ("cym2", CYMB, 99.928)):
        tax[rid] = lin
        hits.append(Hit(rid, pid, 1381, 1.0, 2500.0))
    # the next-closest real relatives, outside the 0.5% window
    for i in range(20):
        tax[f"nav{i}"] = NAVI
        hits.append(Hit(f"nav{i}", 96.1, 1381, 1.0, 2000.0))
    return tax, hits


def _classify(tmp_path, tax, hits, **kw):
    pl = Placement(locus_id="x", marker="18S", query_length=1381)
    classify(hits, _ref(tmp_path, tax), PlaceParams(**kw), pl)
    return pl


def test_phaeodactylum_partial_18s_is_named_to_species(tmp_path):
    tax, hits = _phaeodactylum_hits()
    pl = _classify(tmp_path, tax, hits)
    assert pl.blast_lineage.split(";")[7] == "Phaeodactylum"
    assert pl.blast_rank == "species"
    assert pl.novelty == "known_species"
    assert "minority_tied_hits_overruled" in pl.flags


def test_strict_lca_still_available(tmp_path):
    tax, hits = _phaeodactylum_hits()
    pl = _classify(tmp_path, tax, hits, tie_consensus=1.0)
    assert pl.blast_lineage == "Eukaryota;TSAR;Stramenopiles;Gyrista"
    assert "minority_tied_hits_overruled" not in pl.flags


def test_below_near_identical_the_strict_lca_stands(tmp_path):
    # the same tie pattern 4 points lower is not a known species: no overruling
    tax, hits = _phaeodactylum_hits()
    hits = [Hit(h.ref, h.pident - 4.0, h.aln_len, h.qcov, h.bits) for h in hits]
    pl = _classify(tmp_path, tax, hits)
    assert pl.blast_lineage == "Eukaryota;TSAR;Stramenopiles;Gyrista"
    assert pl.novelty == "new_genus_candidate"
    assert "minority_tied_hits_overruled" not in pl.flags


def test_a_placeholder_majority_never_overrules(tmp_path):
    # held-out Apocalathium: 63 of 68 tied hits are unnamed environmental dinoflagellates
    env = lineage_from_str("Eukaryota;TSAR;Alveolata;Dinoflagellata;Dinophyceae;Dinophyceae_X;Dinophyceae_XX;"
                           "Dinophyceae_XXX;Dinophyceae_XXX_sp.")
    named = lineage_from_str("Eukaryota;TSAR;Alveolata;Dinoflagellata;Dinophyceae;Peridiniales;"
                             "Thoracosphaeraceae;Scrippsiella;Scrippsiella_sp1")
    tax = {f"e{i}": env for i in range(63)} | {f"s{i}": named for i in range(5)}
    hits = [Hit(r, 100.0, 1700, 1.0, 3000.0) for r in tax]
    pl = _classify(tmp_path, tax, hits)
    assert pl.blast_lineage == "Eukaryota;TSAR;Alveolata;Dinoflagellata;Dinophyceae"
    assert "minority_tied_hits_overruled" not in pl.flags


def test_a_real_split_is_not_overruled(tmp_path):
    # 8 of 10 near-identical hits agree: under the 90% bar, so stop where all agree
    tax = {f"pt{i}": PT for i in range(8)} | {"n0": NAVI, "n1": NAVI}
    hits = [Hit(r, 99.9, 1700, 1.0, 3000.0) for r in tax]
    pl = _classify(tmp_path, tax, hits)
    assert pl.blast_lineage == "Eukaryota;TSAR;Stramenopiles;Gyrista"
    assert pl.flags == []


def test_majority_lineage():
    assert majority_lineage([], 0.9) == ()
    assert majority_lineage([PT] * 9 + [NITZ], 0.9) == PT
    assert majority_lineage([PT] * 9 + [NITZ], 1.0) == PT[:4]
    assert majority_lineage([PT] * 8 + [NITZ] * 2, 0.9) == PT[:4]
    # the bar is against all tied hits, not the ones left after each rank
    sp2 = PT[:8] + ("Phaeodactylum_sp.",)
    assert majority_lineage([PT] * 8 + [sp2] + [NITZ], 0.9) == PT[:8]
