"""The contig consensus (votes.consensus) for lineages that lack a rank."""

from __future__ import annotations

import pytest
from conftest import LINEAGES

from euk_qc.taxonomy import parse_lineage_string
from euk_qc.votes import Locus, consensus

RED = "d__Eukaryota;p__Rhodophyta;c__Cyanidiophyceae;g__Cyanidioschyzon"
CRYPTO = "d__Eukaryota;c__Cryptophyceae;g__Guillardia"        # no kingdom and no phylum


def contig(*groups):
    """groups: (lineage, number of loci), every locus with the same weight"""
    loci = [Locus(parse_lineage_string(lin), 100.0, 70.0, None) for lin, n in groups for _ in range(n)]
    return consensus(loci, 0.5).as_string()


@pytest.mark.parametrize("own, name", [(LINEAGES["diatom"], "c__Bacillariophyceae"),
                                       (LINEAGES["hapto"], "c__Prymnesiophyceae"),
                                       (RED, "c__Cyanidiophyceae"), (CRYPTO, "c__Cryptophyceae")])
def test_one_green_locus_does_not_erase_a_lineage_without_a_kingdom(own, name):
    # NCBI gives these groups no kingdom, so the green locus was the only name at that rank;
    # it held no majority and the walk ended at d__Eukaryota
    got = contig((own, 9), (LINEAGES["chlamy"], 1))
    assert name in got and "Viridiplantae" not in got and "Chlorophyta" not in got


def test_the_skipped_rank_needs_a_majority_too():
    assert contig((LINEAGES["diatom"], 5), (LINEAGES["chlamy"], 5)) == "d__Eukaryota"


def test_loci_named_no_deeper_do_not_vote_to_skip_a_rank():
    # six loci known only as Eukaryota say nothing about whether the lineage has a kingdom
    assert contig((LINEAGES["euk_only"], 6), (LINEAGES["diatom"], 3), (LINEAGES["chlamy"], 1)) == "d__Eukaryota"


def test_green_majority_is_unchanged():
    assert contig((LINEAGES["chlamy"], 9), (LINEAGES["diatom"], 1)) == LINEAGES["chlamy"]
