from mag_submit.tables import read_tsv, write_tsv
from test_build import run_build


def test_rebinned_job_does_not_inherit_the_old_name(pilot):
    """Bin names are reused when a job is run again: ns1bin0000 can then be another organism."""
    from conftest import split, write_fasta
    pilot.run("SRR2000001")
    pilot.add_bin("SRR2000001", "bin.1", pilot.genome("A"))
    cfg = pilot.write()
    res = run_build(cfg)
    ov = res.out / "overrides.tsv"
    rows = read_tsv(ov)
    rows[0].update(organism_ncbi="Chlorella vulgaris", ena_taxid="3077")
    write_tsv(ov, list(rows[0]), rows)
    assert len(run_build(cfg).ncbi) == 1        # same contigs: fine
    fasta = pilot.data / "results" / "SRR2000001" / "qc" / "euk_qc" / "bin.1.nuclear.fa"
    write_fasta(fasta, split(pilot.genome("B"), 20_000, "bin.1_ctg"))
    for _ in range(2):                          # the block stays until someone clears it
        res = run_build(cfg)
        assert not res.ncbi and not res.ena
        assert any(c["check"] == "bin_changed" and c["level"] == "FAIL" for c in res.mags[0].checks)
    iso = read_tsv(res.out / "isolates.tsv")
    iso[0]["nuclear_sha1"] = ""
    write_tsv(res.out / "isolates.tsv", list(iso[0]), iso)
    assert len(run_build(cfg).ncbi) == 1
