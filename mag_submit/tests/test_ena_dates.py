from mag_submit.tables import write_tsv
from test_build import run_build


def test_ena_dates_are_iso():
    from mag_submit.metadata import ena_date
    assert [ena_date(x) for x in ("14-Jul-2021", "3-Jan-2020", "Jul-2021", "Jul-2021/Aug-2021", "2021-07", "")] == [
        "2021-07-14", "2020-01-03", "2021-07", "2021-07/2021-08", "2021-07", ""]


def test_ena_sheet_date_is_iso(pilot):
    pilot.run("SRR2000001")
    pilot.add_bin("SRR2000001", "bin.1", pilot.genome("A"))
    cfg = pilot.write()
    write_tsv(pilot.data / "submission" / "source_metadata.tsv", ["run", "collection_date"],
              [{"run": "SRR2000001", "collection_date": "14-Jul-2021"}])
    res = run_build(cfg)
    sheet = (res.out / "ena" / "samples_ERC000047.tsv").read_text(encoding="utf-8").splitlines()
    assert dict(zip(sheet[2].split("\t"), sheet[4].split("\t")))["collection date"] == "2021-07-14"
