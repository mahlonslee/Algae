"""The rbcL references carry NCBI names, the 18S ones PR2 names."""

from __future__ import annotations

import json

import pytest

from algae_markers.pipeline import _classes_disagree
from algae_markers.refdb import RefSet
from algae_markers.taxonomy import (DEFAULT_GROUP_THRESHOLDS, DEFAULT_THRESHOLDS, Thresholds, algal_group,
                                    floor_marker_wide, is_unnamed_species, lineage_from_str)

PR2_OCHRO = "Eukaryota;TSAR;Stramenopiles;Gyrista;"
PLANT = "Eukaryota;Archaeplastida;Streptophyta;Streptophytina;"
NCBI_OCHRO = "Eukaryota;TSAR;TSAR_X;TSAR_X;"


@pytest.mark.parametrize("lineage,group", [
    ("Eukaryota;Cryptista;Cryptista_X;Cryptista_X;Cryptophyceae;Cryptomonadales;;Komma;Komma_caudata", "cryptophytes"),
    (PLANT + "Zygnematophyceae;Desmidiales;Desmidiaceae;Cosmarium;Cosmarium_sp.", "charophytes"),
    ("Eukaryota;Archaeplastida;Archaeplastida_X;Archaeplastida_X;Glaucocystophyceae;;;Cyanophora;C_x", "glaucophytes"),
    (NCBI_OCHRO + "Olisthodiscophyceae;;;Olisthodiscus;O_x", "other_ochrophytes"),
    (PLANT + "Magnoliopsida;;;Oryza;Oryza_sativa", None),
])
def test_algal_group_knows_ncbi_class_names(lineage, group):
    assert algal_group(lineage_from_str(lineage)) == group


def _set(sp, ge, fa=85.7, od=85.2, cl=82.1):
    return Thresholds(species=sp, genus=ge, family=fa, order=od, klass=cl)


RBCL_GROUPS = {"green_algae": _set(96.2, 91.7, 88.1, 87.4, 84.1), "red_algae": _set(97.2, 91.1, 88.7, 86.7, 83.4)}


def test_marker_wide_cutoffs_never_fall_below_every_lineage(tmp_path):
    """rbcL as calibrated on the PC: marker-wide species 87.3, genus 87.1."""
    folder = tmp_path / "rbcL"
    folder.mkdir()
    crypt = "Eukaryota;Cryptista;Cryptista_X;Cryptista_X;Cryptophyceae;Cryptomonadales;;Komma;Komma_caudata"
    (folder / "taxonomy.tsv").write_text(f"r1\t{crypt}\n", encoding="utf-8")
    th = dict(_set(87.3, 87.1).as_dict(), by_group={g: t.as_dict() for g, t in RBCL_GROUPS.items()})
    (folder / "meta.json").write_text(json.dumps({"marker": "rbcL", "thresholds": th, "thresholds_source": "file"}),
                                      encoding="utf-8")
    ref = RefSet.load(folder)
    t = ref.thresholds_for(ref.taxonomy["r1"])
    assert (t.species, t.genus, t.family) == (96.2, 91.1, 85.7)
    assert t.novelty(92.45) == "new_species_candidate"  # was known_species
    assert t.novelty(90.0) == "new_genus_candidate"


def test_shipped_cutoffs_are_unchanged_by_the_floor():
    for marker, groups in DEFAULT_GROUP_THRESHOLDS.items():
        assert floor_marker_wide(DEFAULT_THRESHOLDS[marker], groups) == DEFAULT_THRESHOLDS[marker]
    assert floor_marker_wide(DEFAULT_THRESHOLDS["rbcL"], {}) == DEFAULT_THRESHOLDS["rbcL"]


@pytest.mark.parametrize("name,unnamed", [
    ("Oocystis_sp._LXD61", True), ("uncultured_Pelagomonas", True), ("Chlorellales_XX_sp.", True),
    ("Chlorella_sp.", True), ("Ostreococcus_tauri", False), ("Nitzschia_cf._paleacea", False),
])
def test_unnamed_species(name, unnamed):
    assert is_unnamed_species(name) is unnamed


@pytest.mark.parametrize("pr2,ncbi,disagree", [
    # the same organisms, filed under different class names
    (PR2_OCHRO + "Mediophyceae;O;F;Thalassiosira;T_x", "Eukaryota;TSAR;Bacillariophyta;Bacillariophyta_X;"
     "Thalassiosirophyceae;O;F;Thalassiosira;T_x", False),
    (PLANT + "Zygnemophyceae;O;F;Cosmarium;C_x", PLANT + "Zygnematophyceae;O;F;Cosmarium;C_x", False),
    (PR2_OCHRO + "Chrysophyceae;O;F;Synura;S_x", NCBI_OCHRO + "Synurophyceae;O;F;Synura;S_x", False),
    # an unnamed class is no evidence either way, however many X it carries
    ("Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Chlorophyta_XX;O;F;G;S",
     "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Ulvophyceae;O;F;G;S", False),
    # a diatom nucleus with a haptophyte plastid is a real disagreement
    (PR2_OCHRO + "Mediophyceae;O;F;Thalassiosira;T_x",
     "Eukaryota;Haptista;Haptophyta;Haptophyta_X;Prymnesiophyceae;O;F;G;S", True),
])
def test_class_disagreement_across_the_two_name_systems(pr2, ncbi, disagree):
    assert _classes_disagree(pr2, ncbi) is disagree
