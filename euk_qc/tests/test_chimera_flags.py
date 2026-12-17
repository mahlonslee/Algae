"""Chimera flags (reference gap, missing rank) never change the chimera status."""
from types import SimpleNamespace as NS
from euk_qc.core import chimera, NUCLEAR_KEEP
from euk_qc.params import Params
from euk_qc.taxonomy import Lineage

CAT = sorted(NUCLEAR_KEEP)[0]
GREEN = ("Eukaryota", "Viridiplantae", "Chlorophyta", "Mamiellophyceae", "Mamiellales", None, "Micromonas", None)
PELAGO = ("Eukaryota", None, None, "Pelagophyceae", "Pelagomonadales", None, "Aureococcus", None)


def call(length, ranks, pid, n=3):
    loci = [NS(pident=pid) for _ in range(n)]
    vote = NS(n_loci=n, loci=loci, lineage=Lineage(ranks, frozenset(x for x in ranks if x)))
    return NS(category=CAT, contig=NS(length=length), vote=vote)


def test_no_flags_on_well_referenced_clean_bin():
    out = chimera([call(100_000, GREEN, 90.0) for _ in range(20)], Params())
    assert out["status"] == "pass" and out["flags"] == []
    assert out["reference_gap"]["median_best_hit_pident"] == 90.0


def test_reference_gap_flag_leaves_status():
    out = chimera([call(100_000, GREEN, 45.0) for _ in range(20)], Params())
    assert out["status"] == "pass"
    assert any(f.startswith("reference_gap") for f in out["flags"])


def test_missing_rank_flags_stramenopile_without_failing():
    calls = [call(100_000, GREEN, 90.0) for _ in range(18)] + [call(100_000, PELAGO, 55.0) for _ in range(2)]
    out = chimera(calls, Params())
    assert out["status"] == "pass"                    # verdict unchanged (the known blind spot)
    assert out["missing_rank"]["phylum"]["bp"] == 200_000
    assert any(f.startswith("missing_rank") for f in out["flags"])


def test_weighted_median_follows_bp():
    calls = [call(1_000_000, GREEN, 80.0), call(100_000, GREEN, 40.0), call(100_000, GREEN, 40.0)]
    assert chimera(calls, Params())["reference_gap"]["median_best_hit_pident"] == 80.0


def test_flags_can_be_disabled():
    p = Params(missing_rank_flag=False, reference_gap_pident=0.0)
    calls = [call(100_000, GREEN, 45.0) for _ in range(18)] + [call(100_000, PELAGO, 55.0) for _ in range(2)]
    assert chimera(calls, p)["flags"] == []


RED = ("Eukaryota", None, "Rhodophyta", "Cyanidiophyceae", "Cyanidiales", None, "Cyanidioschyzon", None)
DIATOM = ("Eukaryota", None, None, "Bacillariophyceae", "Naviculales", None, "Phaeodactylum", None)


def test_no_missing_rank_flag_when_own_lineage_lacks_the_rank():
    for own in (RED, DIATOM):
        out = chimera([call(100_000, own, 80.0) for _ in range(20)], Params())
        assert not any(f.startswith("missing_rank") for f in out["flags"]), own


def test_diatom_bin_ranks_without_names_are_not_flagged():
    # the bin's own lineage has no kingdom or phylum, so those ranks can't judge anything;
    # a pelagophyte in it is left to the class-rank warning
    calls = [call(100_000, DIATOM, 80.0) for _ in range(18)] + [call(100_000, PELAGO, 55.0) for _ in range(2)]
    out = chimera(calls, Params())
    assert out["status"] == chimera(calls, Params(missing_rank_flag=False))["status"]
    assert not any(f.startswith("missing_rank") for f in out["flags"])
    assert out["missing_rank"]["phylum"]["own_lineage_unranked"] is True


def test_no_flag_when_most_of_bin_is_unranked_even_across_classes():
    # a diatom bin whose contigs vote for several diatom classes, none with a kingdom
    other = ("Eukaryota", None, None, "Mediophyceae", "Thalassiosirales", None, "Thalassiosira", None)
    calls = [call(100_000, DIATOM, 80.0) for _ in range(10)] + [call(100_000, other, 80.0) for _ in range(10)]
    out = chimera(calls, Params())
    assert not any(f.startswith("missing_rank") for f in out["flags"])
    assert out["missing_rank"]["kingdom"]["own_lineage_unranked"] is True


def test_red_bin_with_pelagophyte_flags_at_phylum_not_kingdom():
    calls = [call(100_000, RED, 80.0) for _ in range(18)] + [call(100_000, PELAGO, 55.0) for _ in range(2)]
    flags = [f for f in chimera(calls, Params())["flags"] if f.startswith("missing_rank")]
    assert len(flags) == 1 and "phylum" in flags[0]
