from mag_submit.tables import read_tsv
from test_build import run_build


def test_quality_claim_matches_the_stated_figures(pilot):
    """euk_qc HQ on relative completeness, raw 88.88%: the sheet said HQ, genome_uploader would say MQ.
    An MQ bin at 95% with rRNA (e.g. capped by the report): genome_uploader would have said HQ."""
    from mag_submit.build import HQ_TEXT, MQ_TEXT
    want_by = {}
    for i, (kw, want) in enumerate([(dict(completeness="88.88", contamination="2.7"), MQ_TEXT),
                                    (dict(completeness="95", contamination="1", tier="MQ"), MQ_TEXT),
                                    (dict(completeness="95", contamination="1"), HQ_TEXT)], 1):
        pilot.run(f"SRR800000{i}")
        pilot.add_bin(f"SRR800000{i}", "bin.1", pilot.genome(f"Q{i}"), **kw)
        want_by[f"SRR800000{i}"] = want
    res = run_build(pilot.write())
    iso = {m.isolate: m.job for m in res.mags}
    sheet = (res.out / "ena" / "samples_ERC000047.tsv").read_text(encoding="utf-8").splitlines()
    cols = sheet[2].split("\t")
    got = {iso[x["sample_alias"]]: x["assembly quality"] for x in (dict(zip(cols, l.split("\t"))) for l in sheet[4:])}
    assert got == want_by
    for u in read_tsv(res.out / "ena" / "genome_uploader.tsv"):      # genome_uploader 3.1.1's own rule
        hq = float(u["completeness"]) >= 90 and float(u["contamination"]) <= 5 and u["rRNA_presence"] == "True"
        assert (HQ_TEXT if hq else MQ_TEXT) == want_by[iso[u["genome_name"]]]
