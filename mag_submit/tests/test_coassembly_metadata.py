from mag_submit.tables import read_tsv, write_tsv
from test_build import run_build


def test_coassembly_never_takes_one_runs_place_or_date(pilot):
    pilot.run("SRR2000001", lat_lon="", country="")
    pilot.run("SRR2000002", lat_lon="", country="")
    pilot.coassembly.append(("mix", ["SRR2000001", "SRR2000002"]))
    pilot.add_bin("co_mix", "bin.1", pilot.genome("A"))
    cfg = pilot.write()
    write_tsv(pilot.data / "submission" / "source_metadata.tsv", ["run", "collection_date", "lat_lon", "geo_loc_name"],
              [{"run": "SRR2000001", "collection_date": "2019", "lat_lon": "10 N 20 E"},
               {"run": "SRR2000002", "collection_date": "2021", "lat_lon": "50 S 70 W", "geo_loc_name": "Chile"}])
    res = run_build(cfg)
    bs = read_tsv(res.out / "ncbi" / "biosample_MIMAG.6.0.tsv")[0]
    assert (bs["lat_lon"], bs["collection_date"]) == ("missing", "missing")
    assert bs["geo_loc_name"] == "Chile"        # the only value there is, but flagged
    assert any(c["check"] == "co-assembly_geo_loc_name" and "only 1 of 2" in c["detail"] for c in res.mags[0].checks)
