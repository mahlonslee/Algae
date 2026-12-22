"""Unit tests for the threshold calibration (no external programs)."""

from __future__ import annotations

import random

import pytest

from algae_markers.calibrate import (
    Trial,
    _prefix_counts,
    algal_group,
    balanced_accuracy,
    calibrate,
    evaluate,
    expected_call,
    fit_threshold,
    fit_thresholds,
    is_placeholder,
    prefix_len,
    truth_depth,
)
from algae_markers.taxonomy import DEFAULT_THRESHOLDS, RANK_INDEX, Thresholds, normalise_lineage


def lin(*names):
    return normalise_lineage(list(names))


GREEN = ("Eukaryota", "Archaeplastida", "Chlorophyta", "Chlorophyta_X", "Mamiellophyceae", "Mamiellales")
OT = lin(*GREEN, "Bathycoccaceae", "Ostreococcus", "Ostreococcus_tauri")
OL = lin(*GREEN, "Bathycoccaceae", "Ostreococcus", "Ostreococcus_lucimarinus")
BP = lin(*GREEN, "Bathycoccaceae", "Bathycoccus", "Bathycoccus_prasinos")
MP = lin(*GREEN, "Mamiellaceae", "Micromonas", "Micromonas_pusilla")
DIATOM = lin("Eukaryota", "TSAR", "Stramenopiles", "Gyrista", "Mediophyceae", "Thalassiosirales",
             "Thalassiosiraceae", "Thalassiosira", "Thalassiosira_pseudonana")
LAND = lin("Eukaryota", "Archaeplastida", "Streptophyta", "Streptophyta_X", "Embryophyceae",
           "Brassicales", "Brassicaceae", "Arabidopsis", "Arabidopsis_thaliana")


def test_placeholders():
    assert is_placeholder("Chlorophyta_X")
    assert is_placeholder("Eustigmatophyceae_XX")
    assert is_placeholder("Chlorella_sp.")
    assert is_placeholder("Mamiellales_X_sp.")
    assert not is_placeholder("Ostreococcus_tauri")
    assert not is_placeholder("Prasino-Clade-9")
    assert not is_placeholder("Xanthophyceae")


def test_algal_group():
    assert algal_group(OT) == "green_algae"
    assert algal_group(DIATOM) == "diatoms"
    assert algal_group(LAND) is None


def test_prefix_len():
    assert prefix_len(OT, OL) == 8
    assert prefix_len(OT, BP) == 7
    assert prefix_len(OT, MP) == 6
    assert prefix_len(OT, DIATOM) == 1


def test_truth_depth():
    treb = lin("Eukaryota", "Archaeplastida", "Chlorophyta", "Chlorophyta_X", "Trebouxiophyceae",
               "Chlorellales", "Chlorellaceae", "Chlorella", "Chlorella_vulgaris")
    refs = {"ot1": OT, "ot2": OT, "ol": OL, "bp": BP, "mp": MP, "dia": DIATOM, "cv": treb}
    counts = _prefix_counts(refs)
    species, genus, family, order = (RANK_INDEX[r] + 1 for r in ("species", "genus", "family", "order"))
    assert truth_depth(OT, None, counts) == species  # a second O. tauri remains
    assert truth_depth(OT, species, counts) == genus  # O. lucimarinus remains
    assert truth_depth(OT, genus, counts) == family  # Bathycoccus remains
    assert truth_depth(OT, family, counts) == order  # Micromonas remains
    # The subdivision is a placeholder, so hiding the class falls to division
    # (Chlorella), not to the unnamed subdivision.
    assert truth_depth(OT, RANK_INDEX["class"] + 1, counts) == RANK_INDEX["division"] + 1
    # Only one O. lucimarinus: hiding the record leaves the genus.
    assert truth_depth(OL, None, counts) == genus


def test_fit_threshold_separable():
    pts = [(99.0 + random.random(), True, "a") for _ in range(50)]
    pts += [(95.0 + random.random(), False, "a") for _ in range(50)]
    thr, acc = fit_threshold(pts)
    assert acc == 1.0
    assert 96.0 < thr <= 99.0


def test_groups_weighted_equally():
    # Group "big" has many points and wants 97; group "small" wants 99.
    pts = [(97.5, True, "big")] * 100 + [(96.5, False, "big")] * 100
    pts += [(99.5, True, "small")] * 5 + [(98.5, False, "small")] * 5
    # A threshold of 97 gets big right and small half right.
    assert balanced_accuracy(pts, 97.0) == pytest.approx(0.75)
    # 99 gets small right and big half right: same score, groups count equally.
    assert balanced_accuracy(pts, 99.0) == pytest.approx(0.75)


def _synthetic_trials(n=300, seed=3):
    """Identity drops by ~3% per rank lost, with noise; thresholds should land
    between the rank means."""
    rng = random.Random(seed)
    trials = []
    mean_by_depth = {9: 99.8, 8: 97.5, 7: 94.5, 6: 91.5, 5: 88.5, 4: 85.0, 3: 83.0, 2: 81.0, 1: 80.0}
    for i in range(n):
        genus = f"E;S;D;D_named;C{i % 7};O{i % 13};F{i % 29};G{i}"
        for depth in (9, 8, 7, 6, 5, 3):
            ident = min(100.0, mean_by_depth[depth] + rng.gauss(0, 0.6))
            trials.append(Trial(query=f"q{i}", group=("g1", "g2")[i % 2], genus=genus, hidden="x",
                                truth_depth=depth, best_identity=ident))
    return trials


def test_fit_thresholds_recovers_gaps():
    th = fit_thresholds(_synthetic_trials(), objective="balanced")
    assert 98.0 < th.species < 99.6
    assert 95.0 < th.genus < 97.5
    assert 92.0 < th.family < 94.5
    assert 89.0 < th.order < 91.5
    assert 85.0 < th.klass < 88.5
    res = evaluate(_synthetic_trials(seed=4), th)
    assert res["overall"]["exact_call_accuracy"] > 0.9


def test_thresholds_monotonic():
    trials = _synthetic_trials()
    th = fit_thresholds(trials)
    vals = [th.for_rank(r) for r in ("species", "genus", "family", "order", "class")]
    assert vals == sorted(vals, reverse=True) and len(set(vals)) == 5


def test_calibrate_reports_cv_and_old():
    res = calibrate(_synthetic_trials(), "18S", DEFAULT_THRESHOLDS["18S"], 300, objective="balanced")
    d = res.to_dict()
    cv = d["cross_validated"]
    assert set(cv) == {"pooled", "by_group", "old", "conservative_by_group"}
    assert set(cv["pooled"]["ranks"]) == {"species", "genus", "family", "order", "class"}
    assert cv["pooled"]["overall"]["exact_call_accuracy"] > 0.85
    # The old 18S thresholds sit at the wrong places for this synthetic data.
    assert cv["old"]["overall"]["exact_call_accuracy"] < cv["pooled"]["overall"]["exact_call_accuracy"]
    assert d["other_objective_thresholds"]["objective"] == "conservative"
    assert set(d["thresholds_by_group"]) == {"g1", "g2"}


def test_thresholds_for_lineage(tmp_path):
    from algae_markers.refdb import RefSet

    green = Thresholds(99.0, 96.0, 94.0, 91.0, 87.0)
    pooled = Thresholds(98.0, 95.0, 93.0, 90.0, 86.0)
    ref = RefSet(marker="18S", folder=tmp_path, taxonomy={}, thresholds=pooled, group_thresholds={"green_algae": green})
    assert ref.thresholds_for(OT) is green
    assert ref.thresholds_for(DIATOM) is pooled
    assert ref.thresholds_for(LAND) is pooled


def test_threshold_json_roundtrip():
    from algae_markers.taxonomy import thresholds_from_dict, thresholds_to_dict

    pooled = Thresholds(98.0, 95.0, 93.0, 90.0, 86.0)
    d = thresholds_to_dict(pooled, {"diatoms": Thresholds(99.0, 97.0, 95.0, 92.0, 88.0)})
    p2, g2 = thresholds_from_dict(d)
    assert p2 == pooled and g2["diatoms"].genus == 97.0
    assert thresholds_from_dict(pooled.as_dict()) == (pooled, {})


def test_expected_call_ambiguous_with_placeholder():
    # Query family is a placeholder; closest remaining shares only the order.
    t = Trial(query="q", group="g", genus="E;S;D;D_X;C;O;O_X;G", hidden="genus", truth_depth=6, best_identity=95.0)
    assert expected_call(t) is None
    t2 = Trial(query="q", group="g", genus="E;S;D;D_X;C;O;F;G", hidden="genus", truth_depth=7, best_identity=95.0)
    assert expected_call(t2) == "new_genus_candidate"
    t3 = Trial(query="q", group="g", genus="E;S;D;D_X;C;O;F;G", hidden="self", truth_depth=9, best_identity=100.0)
    assert expected_call(t3) == "known_species"


def test_conservative_keeps_most_relatives_above():
    trials = _synthetic_trials()
    th = fit_thresholds(trials)  # conservative, keep 0.9
    # Tests whose closest relative is a congener (not a conspecific): about
    # 90% at or above the genus cut-off.
    same_genus = [t.score for t in trials if t.truth_depth == 8]
    share = sum(s >= th.genus for s in same_genus) / len(same_genus)
    assert 0.88 <= share <= 0.95
    res = evaluate(trials, th)
    assert res["overall"]["false_new_genus_rate"] <= 0.1


def test_rank_without_data_falls_back():
    trials = [t for t in _synthetic_trials() if t.truth_depth != 6]  # no 'shares order only' tests
    for t in trials:  # make every family unnamed, so no family tests are defined
        parts = t.genus.split(";")
        parts[6] = parts[5] + "_X"
        t.genus = ";".join(parts)
    with pytest.raises(ValueError):
        fit_thresholds(trials)
    fb = Thresholds(99.0, 97.0, 95.5, 92.0, 88.0)
    th = fit_thresholds(trials, fallback=fb)
    assert th.family == 95.5


def test_monotone_pools_violators_and_clips_fallbacks():
    from algae_markers.calibrate import _monotone

    # Ranks the marker cannot tell apart come out reversed: pooled to their mean.
    out = _monotone({"species": 97.4, "genus": 97.8, "family": 98.0, "order": 98.1, "class": 96.1},
                    {"species", "genus", "family", "order", "class"})
    vals = [out[r] for r in ("species", "genus", "family", "order", "class")]
    assert vals == sorted(vals, reverse=True) and len(set(vals)) == 5
    assert abs(sum(vals[:4]) / 4 - (97.4 + 97.8 + 98.0 + 98.1) / 4) < 0.05
    # A fallback (family) below a fitted coarser rank is lifted, not the reverse.
    out = _monotone({"species": 99.0, "genus": 98.3, "family": 84.8, "order": 96.3, "class": 87.2},
                    {"species", "genus", "order", "class"})
    assert out["order"] == 96.3 and 96.3 < out["family"] < 98.3


def test_follows_package_defaults():
    from algae_markers.taxonomy import RULE_OF_THUMB_THRESHOLDS, follows_package_defaults

    rot = RULE_OF_THUMB_THRESHOLDS["18S"].as_dict()
    assert follows_package_defaults({"marker": "18S", "thresholds": rot, "thresholds_source": "package_default"})
    assert not follows_package_defaults({"marker": "18S", "thresholds": rot, "thresholds_source": "file"})
    # Older folders without the key: the old default values mean "defaults"...
    assert follows_package_defaults({"marker": "18S", "thresholds": rot})
    # ...but values from a custom --thresholds file are kept.
    custom = dict(rot, genus=95.0)
    assert not follows_package_defaults({"marker": "18S", "thresholds": custom})


def test_refset_load_keeps_custom_thresholds_of_old_folders(tmp_path):
    import json as _json

    from algae_markers.refdb import RefSet
    from algae_markers.taxonomy import DEFAULT_THRESHOLDS, RULE_OF_THUMB_THRESHOLDS

    (tmp_path / "taxonomy.tsv").write_text("a\tEukaryota\n", encoding="utf-8")
    custom = dict(RULE_OF_THUMB_THRESHOLDS["18S"].as_dict(), genus=95.0)
    (tmp_path / "meta.json").write_text(_json.dumps({"marker": "18S", "thresholds": custom}), encoding="utf-8")
    assert RefSet.load(tmp_path).thresholds.genus == 95.0
    old = RULE_OF_THUMB_THRESHOLDS["18S"].as_dict()
    (tmp_path / "meta.json").write_text(_json.dumps({"marker": "18S", "thresholds": old}), encoding="utf-8")
    assert RefSet.load(tmp_path).thresholds == DEFAULT_THRESHOLDS["18S"]


def test_pipeline_searches_as_deep_as_the_calibration():
    from algae_markers.calibrate import CalibrateParams
    from algae_markers.place import PlaceParams

    assert PlaceParams.max_target_seqs >= CalibrateParams.first_pass_targets
