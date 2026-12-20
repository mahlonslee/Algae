"""Ploidy check: duplicated markers that look like a second allele, not a second organism.

Finished genomes of diploid and polyploid algae score 10 to 65% duplicated on odb12.2
(Fistulifera solaris, Fragilariopsis cylindrus, Emiliania huxleyi CCMP1516, Galdieria
partita; research/papers/ceiling/ in the project). Their duplicate copies share a median
0.21 to 1.0 of their 21-mers and sit on contigs of the same GC; a merge of two congeneric
species shares 0.12 or less, but two strains at 94% ANI share about 0.43 (the merged
Bathycoccus bin on the PC mock). So the check only labels a bin possible_ploidy, when
sequence, depth, GC and Tiara agree, for review. It never changes duplication or the tier."""

from __future__ import annotations

import csv
import json

from conftest import Scenario


def config(root, **kw):
    p = root / "params.json"
    p.write_text(json.dumps({"hq_requires_rrna": False, **kw}))
    return ["--config", str(p)]


def diploid(copy_depth=30.0, copy_tiara=("eukarya", "n/a"), allele_like=True, divergence=0.03):
    """A 23-contig alga with 92 of 100 markers, and four more contigs that repeat the markers
    of the first four: 16 markers duplicated. allele_like copies carry the first contig's
    sequence with a share of bases changed; otherwise they are unrelated sequence."""
    s = Scenario(n_markers=100, seed=7)
    for i in range(23):
        s.contig(f"alg_{i}", 60_000, 30.0, taxon="chlamy", tiara=("eukarya", "n/a"),
                 markers=4, pident=55.0)
    for i in range(4):
        ids = [f"m{4 * i + j:04d}" for j in range(4)]
        kw = {"copy_of": f"alg_{i}", "divergence": divergence} if allele_like else {}
        s.contig(f"alt_{i}", 60_000, copy_depth, taxon="chlamy", tiara=copy_tiara,
                 marker_ids=ids, pident=55.0, **kw)
    return s


def test_allele_like_copies_are_labelled_but_keep_their_grade(tmp_root):
    on = diploid().run(tmp_root / "on", *config(tmp_root))
    off = diploid().run(tmp_root / "off", *config(tmp_root, ploidy_check=False))
    m = on["markers"]
    assert m["duplication"] == 16.0
    assert m["ploidy_check"]["status"] == "pass", m["ploidy_check"]
    assert m["duplication_ploidy_like"] == 16.0
    assert m["duplication_effective"] == 16.0                 # label only
    flag, = [f for f in on["flags"] if f.startswith("possible_ploidy")]
    assert "grade unchanged" in flag
    assert on["tier"] == off["tier"] == "LQ"
    assert off["markers"]["ploidy_check"]["status"] == "not_run"
    assert not any(f.startswith("possible_ploidy") for f in off["flags"])


def test_close_species_pair_passes_the_check_and_keeps_its_grade(tmp_root):
    """Like the PC mock's Bathycoccus merge (94% ANI): the check cannot tell it from a
    diploid, which is why it is a label and not a grade change."""
    r = diploid(divergence=0.06).run(tmp_root, *config(tmp_root))
    assert r["markers"]["ploidy_check"]["status"] == "pass"
    assert r["markers"]["duplication_effective"] == 16.0
    assert r["tier"] == "LQ"


def test_two_species_merge_fails_on_sequence(tmp_root):
    r = diploid(allele_like=False).run(tmp_root, *config(tmp_root))
    pc = r["markers"]["ploidy_check"]
    assert pc["status"] == "fail"
    assert pc["median_kmer_share"] < 0.18
    assert any("two species" in x for x in pc["reasons"])
    assert r["markers"]["duplication_effective"] == 16.0
    assert any(f.startswith("ploidy_check_failed") for f in r["flags"])
    assert r["tier"] == "LQ"


def test_copies_at_another_depth_fail(tmp_root):
    r = diploid(copy_depth=95.0).run(tmp_root, *config(tmp_root))
    pc = r["markers"]["ploidy_check"]
    assert pc["status"] == "fail"
    assert any("different depths" in x for x in pc["reasons"])
    assert r["tier"] == "LQ"


def test_copies_tiara_calls_prokaryote_fail(tmp_root):
    r = diploid(copy_tiara=("bacteria", "n/a")).run(tmp_root, *config(tmp_root))
    pc = r["markers"]["ploidy_check"]
    assert pc["status"] == "fail"
    assert any("Tiara" in x for x in pc["reasons"])
    assert r["markers"]["duplication_effective"] == 16.0


def test_too_few_duplicated_markers_do_not_run(tmp_root):
    r = diploid().run(tmp_root, *config(tmp_root, ploidy_min_markers=40))
    pc = r["markers"]["ploidy_check"]
    assert pc["status"] == "not_run"
    assert r["markers"]["duplication_effective"] == 16.0


def test_summary_column_is_appended(tmp_root):
    r = diploid().run(tmp_root, *config(tmp_root))
    row, = csv.DictReader(open(r["_out"] / "summary.tsv"), delimiter="\t")
    cols = list(row)                    # appended after the older columns, before the field-standards ones
    assert cols.index("duplication_ploidy_like") == cols.index("duplication_tier") - 1
    assert row["duplication_ploidy_like"] == "16.0"
