from opus_onephase.engine import Params
from opus_onephase.replicon_filter import euk_rescue


def test_soup_with_eukaryote_markers_is_kept():
    # SRR29606237 ns1bin0000: parked as soup_scg_dup with 58 eukaryote markers
    assert euk_rescue("soup_scg_dup", 58, 25) == "soup_scg_dup"
    assert euk_rescue("soup_shattered", 25, 25) == "soup_shattered"
    assert euk_rescue("soup_strain", 40, 25) == "soup_strain"


def test_bacterial_soups_and_other_reasons_stay_parked():
    assert euk_rescue("soup_scg_dup", 3, 25) is None          # a bacterial soup
    assert euk_rescue("soup_scg_dup", 24, 25) is None
    assert euk_rescue("sub150k_incoherent", 99, 25) is None   # not a soup reason
    assert euk_rescue(None, 99, 25) is None                   # already kept
    assert euk_rescue("soup_scg_dup", 99, 0) is None          # switched off


def test_default_is_on():
    assert Params().euk_rescue_min == 25
