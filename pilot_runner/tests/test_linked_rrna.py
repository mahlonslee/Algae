"""A linked 18S of another organism (Ace Lake SRR7528442 ns1bin0000, 2026-12-22): link-rrna tied a
Mantoniella antarctica rDNA component to a Micromonas genome, and that 18S alone made it HQ. The
report flags a linked 18S whose lineage disagrees with the bin, and grades the bin without it."""

from __future__ import annotations

import csv

import pytest

from test_ani import ani_row, write_ani
from test_controls import make_cfg, run, set_state
from test_results import FUNGUS as FUNGAL_18S, OST, locus, placement, qc, write_job
from pilot_runner.results import hq_without_linked_rrna, linked_18s_conflict

MANT = ("Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Mamiellaceae;"
        "Mantoniella;Mantoniella_antarctica")
MICRO = ("Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Mamiellophyceae;Mamiellales;Mamiellaceae;"
         "Micromonas;Micromonas_polaris")
FUNGUS = "Eukaryota;Obazoa;Opisthokonta;Fungi;Ascomycota;Pezizomycotina;Dothideomycetes"
CYANIDIO = ("Eukaryota;Archaeplastida;Rhodophyta;Rhodophyta_X;Cyanidiophyceae;Cyanidiales;Cyanidiaceae;"
            "Cyanidioschyzon;Cyanidioschyzon_merolae")
CHLAMY_X = "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Chlorophyceae;Chlamydomonadales;Chlamydomonadales_X"


@pytest.mark.parametrize("linked,own,genus,why", [
    (MANT, "", "Micromonas", "Mantoniella, the bin's genome Micromonas"),     # the Ace Lake case
    (MICRO, "", "Micromonas", ""),
    (MANT, "", "", ""),                                  # no genus for the bin: not judged
    (FUNGUS, CYANIDIO, "Cyanidioschyzon", "own 18S says Archaeplastida, the linked one Obazoa"),
    (FUNGUS, "", "Cyanidioschyzon", ""),                 # names no genus, and no own 18S to compare
    (CHLAMY_X, "", "Chlamydomonas", ""),                 # PR2 placeholders are not names
    (OST, OST, "Ostreococcus", ""),
    ("Eukaryota;TSAR;Stramenopiles;Gyrista;Eustigmatophyceae;Eustigmatales;Monodopsidaceae;"
     "Microchloropsis;Microchloropsis_gaditana", "", "Nannochloropsis", ""),   # synonyms
])
def test_linked_18s_conflict(linked, own, genus, why):
    got = linked_18s_conflict(linked, own, genus)
    assert (why in got and got) if why else got == "", got


def test_hq_without_linked_rrna():
    assert not hq_without_linked_rrna({"nuclear_rrna": "", "nuclear_rrna_linked": "18S"})
    assert hq_without_linked_rrna({"nuclear_rrna": "28S", "nuclear_rrna_linked": "18S"})
    assert not hq_without_linked_rrna({"nuclear_rrna": "18S,28S", "hq_rrna_rule": "all"})
    assert hq_without_linked_rrna({"nuclear_rrna": "18S,28S,5.8S", "hq_rrna_rule": "all"})


def _job(cfg, store, own_rrna, linked_lin, ani_org="Micromonas sp. ASP10-01a"):
    write_job(cfg.results_dir / "SRR0000009",
              [qc("ns1bin0000", "HQ", 90.2, 2.8, lineage="d__Eukaryota;p__Chlorophyta;c__Mamiellophyceae",
                  nuclear_rrna=own_rrna, nuclear_rrna_linked=["18S"])],
              [{"bin": "ns1bin0000"}, {"bin": "ns1bin0000__linked_18S", "n_18S": 1, "nuclear_lineage": linked_lin,
                                       "nuclear_novelty": "known_species", "nuclear_best_identity": 100.0}], [], [])
    write_ani(cfg.results_dir / "SRR0000009" / "ani", [ani_row("ns1bin0000", "known_species", "99.32", "98.3",
                                                               "GCA_001430725.1", ani_org)])
    set_state(store, "SRR0000009", "done")
    out, _, _ = run(cfg, store)
    with open(out / "pilot_bins.tsv", newline="", encoding="utf-8-sig") as fh:
        row, = [r for r in csv.DictReader(fh, delimiter="\t") if r["job"] == "SRR0000009"]
    return row


def test_ace_lake_bin_is_mq_without_the_other_organisms_18s(tmp_path):
    cfg, store = make_cfg(tmp_path)
    row = _job(cfg, store, [], MANT)
    assert row["tier"] == "MQ" and row["qc_tier"] == "HQ"
    assert "linked_18S_other_organism" in row["needs_review"]
    assert "Mantoniella" in row["linked_18S_conflict"] and "HQ only with a linked 18S" in row["reasons"]
    assert row["linked_18S_taxon"].endswith("Mantoniella")      # still shown
    assert row["call"] == "known_species"                         # the genome names it, as before


def test_own_rrna_keeps_hq_and_flags(tmp_path):
    cfg, store = make_cfg(tmp_path)
    row = _job(cfg, store, ["28S"], MANT)
    assert row["tier"] == "HQ" and "linked_18S_other_organism" in row["needs_review"]


def test_matching_linked_18s_changes_nothing(tmp_path):
    cfg, store = make_cfg(tmp_path)
    row = _job(cfg, store, [], MICRO)
    assert row["tier"] == "HQ" and "linked_18S_other_organism" not in row["needs_review"]
    assert row["linked_18S_conflict"] == ""


def test_a_set_aside_host_18s_is_not_compared_with_the_linked_one(tmp_path):
    """A red alga holding one fungal rDNA contig, whose own linked 18S is right: the report already
    sets the fungal 18S aside (host_18S_overruled), so it cannot make the linked one look foreign."""
    cfg, store = make_cfg(tmp_path)
    write_job(cfg.results_dir / "SRR0000009",
              [qc("ns1bin0000", "HQ", 92.0, 0.5, alga="algal_lineage_no_plastid", plastid_bp=0,
                  lineage="d__Eukaryota;p__Rhodophyta;c__Cyanidiophyceae", nuclear_rrna=[],
                  nuclear_rrna_linked=["18S"])],
              [{"bin": "ns1bin0000", "n_18S": 1, "nuclear_lineage": FUNGAL_18S, "nuclear_novelty": "known_species",
                "nuclear_best_identity": 100.0, "flags": "host_fungus,no_plastid_marker"},
               {"bin": "ns1bin0000__linked_18S", "n_18S": 1, "nuclear_lineage": CYANIDIO,
                "nuclear_novelty": "known_species", "nuclear_best_identity": 100.0}],
              [placement("ns1bin0000:18S_x:1", "18S", 100.0, FUNGAL_18S, "known_species")],
              [locus("ns1bin0000:18S_x:1", "ns1bin0000", "18S")])
    write_ani(cfg.results_dir / "SRR0000009" / "ani", [ani_row("ns1bin0000", "known_species", "99.9", "99.0",
                                                               "GCF_000091205.1", "Cyanidioschyzon merolae 10D")])
    set_state(store, "SRR0000009", "done")
    out, _, _ = run(cfg, store)
    with open(out / "pilot_bins.tsv", newline="", encoding="utf-8-sig") as fh:
        row, = [r for r in csv.DictReader(fh, delimiter="\t") if r["job"] == "SRR0000009"]
    assert "host_18S_overruled" in row["needs_review"]
    assert row["linked_18S_conflict"] == "" and row["tier"] == "HQ"


@pytest.mark.parametrize("ani_org", ["uncultured Micromonas", "[Micromonas] commoda", "Mamiellophyceae sp. UTEX LB 991"])
def test_an_ncbi_name_that_does_not_start_with_the_genus_is_no_conflict(tmp_path, ani_org):
    """The first word of such names is not a genus, so a correct linked 18S looked foreign and HQ became MQ."""
    cfg, store = make_cfg(tmp_path)
    row = _job(cfg, store, [], MICRO, ani_org)
    assert row["linked_18S_conflict"] == "" and row["tier"] == "HQ"


@pytest.mark.parametrize("name,genus", [
    ("Micromonas commoda", "Micromonas"), ("uncultured Micromonas", "Micromonas"), ("[Myrmecia] bisecta", "Myrmecia"),
    ("Trebouxiophyceae sp. KSI-1", ""), ("Chlorophyta sp.", ""), ("uncultured alga", ""), ("", ""),
])
def test_ncbi_genus(name, genus):
    from pilot_runner.results import ncbi_genus
    assert ncbi_genus(name) == genus
