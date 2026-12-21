"""Field-standards options (18 Dec 2026): tier duplication basis, HQ rRNA rule, EukCC reader."""

import pytest

from euk_qc.params import Params
from euk_qc.readers import read_eukcc


def test_defaults_raw_duplication_and_any_rule():
    p = Params()
    assert p.tier_duplication == "raw"
    assert p.hq_rrna_rule == "any"
    assert p.hq_rrna_types == ["18S", "28S", "5.8S"]


@pytest.mark.parametrize("kw", [{"tier_duplication": "adjusted"}, {"hq_rrna_rule": "most"}])
def test_bad_values_rejected(kw):
    with pytest.raises(ValueError):
        Params(**kw)


def test_read_eukcc(tmp_path):
    good = tmp_path / "eukcc.tsv"
    good.write_text("bin\tcompleteness\tcontamination\tncbi_lng\tncbi_lng_names\n"
                    "sampleA.bin.3.fa\t91.2\t1.5\t2759\tEukaryota\n"
                    "sampleA.bin.4.fasta.gz\tNA\tNA\tNA\tNA\n")
    bad = tmp_path / "bad_quality.tsv"
    bad.write_text("fasta\tcompleteness\tcontamination\tncbi_lng\tncbi_lng_names\n"
                   "x/sampleA.bin.9.fa\t40\t2\t2759\tEukaryota\n")
    g = read_eukcc(good)
    assert g["sampleA.bin.3"]["completeness"] == 91.2 and not g["sampleA.bin.3"]["bad_quality"]
    assert g["sampleA.bin.4"]["completeness"] is None and g["sampleA.bin.4"]["lineage"] == ""
    assert read_eukcc(bad)["sampleA.bin.9"]["bad_quality"] is True


def test_not_a_eukcc_table(tmp_path):
    f = tmp_path / "x.tsv"
    f.write_text("a\tb\n1\t2\n")
    with pytest.raises(ValueError):
        read_eukcc(f)
