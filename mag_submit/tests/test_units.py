import http.server
import json
import threading
import urllib.parse

import pytest

from mag_submit import fasta as fa
from mag_submit.metadata import (Eutils, ena_metagenomes, merge_sources, metagenome_for, ncbi_latlon,
                                 parse_biosamples, parse_latlon, valid_date, fetch_biosamples, fetch_runinfo)
from mag_submit.naming import named_ranks, propose


def test_clean_fasta(tmp_path):
    f = tmp_path / "x.fa"
    f.write_text(">a circular=true\n" + "NNACGT" * 50 + "NN\n>b\nACGT\n>c\nNNNN\n>a\n" + "ACGTR" * 60 + "\n>d\n"
                 + "ACGTR" * 60 + "\n")
    res = fa.clean(fa.read_fasta(f))
    assert [c.id for c in res.contigs] == ["a", "a", "d"]
    assert res.trimmed == 1 and res.trimmed_bp == 4
    assert res.dropped_short == 1 and res.dropped_all_n == 1
    assert res.duplicate_ids == 1 and res.duplicate_seqs == 1
    assert res.contigs[0].circular and not res.contigs[1].circular
    assert not res.contigs[0].seq.startswith("N")
    g = tmp_path / "y.fa"
    g.write_text(">a\nACGT-ACGT\n")
    assert "not IUPAC" in fa.clean(fa.read_fasta(g)).problems[0]


def test_solver_circ_suffix():
    """MS-1: '_circ' at the end of the id marks a closed circle; 'circ' elsewhere does not."""
    C = lambda h: fa.Contig(h.split()[0], h, "ACGT", "chloroplast")  # noqa: E731
    assert C("ns1circ0000_c0_len2000_circ").circular
    assert C("ns1circ0000_c0_len2000_circ depth=12").circular
    for h in ("ns1circ0000_c0_len2000", "circle_1", "pt_circle", "x_circular_y", "contig_circ2",
              "a b_circ", "pt_circ_3"):
        assert not C(h).circular, h


def test_read_gz(tmp_path):
    import gzip
    p = tmp_path / "x.fa.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(">x desc\nacgt\nacgt\n")
    c = fa.read_fasta(p)[0]
    assert c.id == "x" and c.seq == "ACGTACGT"


def test_dates_and_coordinates():
    for ok in ("2021", "2021-07", "2021-07-14", "14-Jul-2021", "Jul-2021", "2020-01/2020-03",
               "2021-07-14T10:00Z", "missing", "not collected"):
        assert valid_date(ok), ok
    for bad in ("2021-13-01", "14/07/2021", "July 2021", "", "unknown"):
        assert not valid_date(bad), bad
    assert parse_latlon("44.7986 N 110.7207 W") == (44.7986, -110.7207)
    assert parse_latlon("-33.9, 151.2") == (-33.9, 151.2)
    assert parse_latlon("91 N 10 E") is None and parse_latlon("") is None
    assert ncbi_latlon("-33.9, 151.2") == "33.9 S 151.2 E"


def test_metagenome_names():
    acc = ena_metagenomes()
    assert "marine metagenome" in acc and "coral metagenome" in acc and len(acc) > 300
    assert metagenome_for("seawater metagenome", "marine_plankton", acc) == ("seawater metagenome", "source BioSample")
    assert metagenome_for("Paramecium bursaria", "symbiont_host", acc)[0] == "ciliate metagenome"
    assert metagenome_for("Cassiopea andromeda", "symbiont_host", acc)[0] == "jellyfish metagenome"
    assert metagenome_for("biocrust metagenome", "biocrust", acc)[0] == "soil crust metagenome"
    assert metagenome_for("Chlamydomonas reinhardtii", "other", acc) == ("", "")


def test_names():
    lin = "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Trebouxiophyceae;Chlorellales;Chlorellaceae;Chlorella;Chlorella_sp."
    assert named_ranks(lin)[-1] == ("genus", "Chlorella")
    p = propose({}, {"nuclear_lineage": lin})
    assert p["organism_proposed"] == "Chlorella sp." and p["organism_ena_proposed"] == "uncultured Chlorella sp."
    p = propose({"ani_call": "known_species", "ani_organism": "Chlorella vulgaris NIES-227", "ani": "98"},
                {"nuclear_lineage": lin})
    assert p["organism_proposed"] == "Chlorella vulgaris" and p["name_rank"] == "species"
    p = propose({}, {"nuclear_lineage": "Eukaryota;TSAR;Stramenopiles;Gyrista;Bacillariophyceae;"
                                        "Bacillariophyceae_X;Bacillariophyceae_XX;Bacillariophyceae_XXX;x"})
    assert p["organism_proposed"] == "Bacillariophyceae sp."
    p = propose({"qc_lineage": ""}, {})
    assert p["organism_proposed"] == ""


BIOSAMPLE_XML = b"""<?xml version="1.0"?>
<BioSampleSet><BioSample accession="SAMN1">
<Description><Organism taxonomy_id="408172" taxonomy_name="marine metagenome"/></Description>
<Attributes>
<Attribute attribute_name="collection_date" harmonized_name="collection_date">2019-06-02</Attribute>
<Attribute attribute_name="geo_loc_name" harmonized_name="geo_loc_name">USA: Monterey Bay</Attribute>
<Attribute attribute_name="lat_lon" harmonized_name="lat_lon">36.8 N 121.9 W</Attribute>
<Attribute attribute_name="env_biome">marine biome</Attribute>
<Attribute attribute_name="depth" harmonized_name="depth">5 m</Attribute>
</Attributes></BioSample></BioSampleSet>"""
RUNINFO = b"Run,ReleaseDate,Platform,Model,BioProject,BioSample,ScientificName,LibraryLayout\n" \
          b"SRR1,2020,ILLUMINA,Illumina NovaSeq 6000,PRJNA1,SAMN1,marine metagenome,PAIRED\n"


def test_parse_biosample():
    r = parse_biosamples(BIOSAMPLE_XML)["SAMN1"]
    assert r["collection_date"] == "2019-06-02" and r["env_broad_scale"] == "marine biome"
    assert r["source_organism"] == "marine metagenome"


@pytest.fixture
def fake_eutils():
    calls = []

    class H(http.server.BaseHTTPRequestHandler):
        def do_POST(self):
            q = urllib.parse.parse_qs(self.rfile.read(int(self.headers["Content-Length"])).decode())
            calls.append((self.path, q))
            if self.path.endswith("esearch.fcgi"):
                body = json.dumps({"esearchresult": {"count": "1", "webenv": "W", "querykey": "1"}}).encode()
            elif q.get("db") == ["sra"]:
                body = RUNINFO
            else:
                body = BIOSAMPLE_XML
            self.send_response(200)
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *a):
            pass

    srv = http.server.HTTPServer(("127.0.0.1", 0), H)
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    yield f"http://127.0.0.1:{srv.server_port}", calls
    srv.shutdown()


def test_fetch(fake_eutils):
    url, calls = fake_eutils
    eu = Eutils(url, pause=0)
    ri = fetch_runinfo(eu, ["SRR1"])
    assert ri["SRR1"]["Model"] == "Illumina NovaSeq 6000"
    bs = fetch_biosamples(eu, ["SAMN1"])
    assert bs["SAMN1"]["geo_loc_name"] == "USA: Monterey Bay"
    assert any("SRR1[Accession]" in q.get("term", [""])[0] for _, q in calls)


def test_fetch_command(pilot, fake_eutils):
    from mag_submit.cli import main
    from mag_submit.tables import read_tsv, write_tsv
    url, _ = fake_eutils
    pilot.run("SRR1")
    pilot.add_bin("SRR1", "bin.1", pilot.genome("A"))
    cfg = pilot.write()
    cfg.write_text(cfg.read_text() + f"[fetch]\neutils = '{url}'\n")
    assert main(["fetch-metadata", "--config", str(cfg)]) == 0
    path = pilot.data / "submission" / "source_metadata.tsv"
    rows = read_tsv(path)
    assert rows[0]["collection_date"] == "2019-06-02" and rows[0]["instrument_model"] == "Illumina NovaSeq 6000"
    rows[0]["collection_date"] = "2019-06"
    rows[0]["depth"] = ""
    write_tsv(path, list(rows[0].keys()), rows)
    assert main(["fetch-metadata", "--config", str(cfg)]) == 0
    rows = read_tsv(path)
    assert rows[0]["collection_date"] == "2019-06" and rows[0]["depth"] == "5 m"   # edit kept, gap refilled
    assert main(["build", "--config", str(cfg)]) == 0
    from mag_submit.tables import read_tsv as rt
    bs = rt(pilot.data / "submission" / "ncbi" / "biosample_MIMAG.6.0.tsv")[0]
    assert bs["geo_loc_name"] == "USA: Monterey Bay" and bs["collection_date"] == "2019-06"
    assert bs["env_broad_scale"] == "marine biome"


def test_merge_sources():
    old = [{"run": "SRR1", "collection_date": "2019", "depth": ""}]
    new = [{"run": "SRR1", "collection_date": "2020", "depth": "5 m"}, {"run": "SRR2", "collection_date": "2021"}]
    m = merge_sources(old, new)
    assert m[0]["collection_date"] == "2019" and m[0]["depth"] == "5 m" and m[1]["run"] == "SRR2"
    assert merge_sources(old, new, refresh=True)[0]["collection_date"] == "2020"


def test_names_from_euk_qc_lineage_and_unnamed_species():
    """euk_qc's own lineage has rank prefixes; an unnamed published species still gives its genus."""
    lin = "d__Eukaryota;k__Viridiplantae;p__Chlorophyta;c__Mamiellophyceae"
    p = propose({"qc_lineage": lin}, {})
    assert p["organism_proposed"] == "Mamiellophyceae sp." and p["name_rank"] == "class"
    assert p["lineage"] == "Eukaryota;Viridiplantae;Chlorophyta;Mamiellophyceae"
    p = propose({"qc_lineage": lin, "ani_call": "known_species", "ani_organism": "Ostreococcus sp. Co_Eukbin6",
                 "ani": "99.81"}, {})
    assert p["organism_proposed"] == "Ostreococcus sp." and p["name_rank"] == "genus"
    p = propose({"qc_lineage": lin, "ani_call": "known_species", "ani_organism": "uncultured Bathycoccus"}, {})
    assert p["organism_proposed"] == "Bathycoccus sp."
    p = propose({"qc_lineage": lin, "ani_call": "new_species", "ani_organism": "Ostreococcus sp. Co_Eukbin6"}, {})
    assert p["organism_proposed"] == "Mamiellophyceae sp."


def test_a_class_or_order_in_an_ncbi_name_is_not_a_genus():
    """'Trebouxiophyceae sp. KSI-1' gave the name 'Trebouxiophyceae sp.' at rank genus, over the bin's own genus."""
    row = {"ani_call": "known_species", "ani_organism": "Trebouxiophyceae sp. KSI-1", "ani": "99.1",
           "qc_lineage": "d__Eukaryota;p__Chlorophyta;c__Trebouxiophyceae;g__Chlorella"}
    p = propose(row, {})
    assert (p["organism_proposed"], p["name_rank"]) == ("Chlorella sp.", "genus")
    p = propose({**row, "qc_lineage": "d__Eukaryota;p__Chlorophyta;c__Trebouxiophyceae"}, {})
    assert (p["organism_proposed"], p["name_rank"]) == ("Trebouxiophyceae sp.", "class")
