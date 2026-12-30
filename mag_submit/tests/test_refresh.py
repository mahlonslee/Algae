from mag_submit.metadata import merge_sources


def test_refresh_keeps_values_when_the_lookup_finds_nothing():
    old = [{"run": "SRR1", "collection_date": "2019", "lat_lon": "1 N 2 E", "fetched": "yes", "notes": ""}]
    new = [{"run": "SRR1", "collection_date": "", "lat_lon": "", "fetched": "", "notes": "BioSample not found"}]
    r = merge_sources(old, new, refresh=True)[0]
    assert (r["collection_date"], r["lat_lon"], r["notes"]) == ("2019", "1 N 2 E", "BioSample not found")
