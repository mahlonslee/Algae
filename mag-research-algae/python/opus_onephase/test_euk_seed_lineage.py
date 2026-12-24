"""euk_markers.lineage_markers: seed-sized bins become host candidates only when seed_bp is set (binner-split 0002)."""
from collections import Counter

from . import euk_markers as M


def _contigs(mb):
    return [("c", False, "A" * int(mb * 1e6))]


def _run(**kw):
    bins = {"big": _contigs(4.0), "seed": _contigs(1.8), "tiny": _contigs(0.4)}
    uni = {"big": 40, "seed": 12, "tiny": 3}
    keep = M.scan_bins, M.kept_markers
    def scan(cs, d, **_):
        if str(d) == "U":
            return {b: Counter(f"u{i}" for i in range(uni[b])) for b in cs}
        return {b: Counter(f"m{i}" for i in range(60)) for b in cs}
    M.scan_bins, M.kept_markers = scan, lambda d, **_: [f"m{i}" for i in range(600)]
    try:
        return M.lineage_markers(bins, ["U", "L"], host_bp=3e6, min_bp=50e3, **kw)
    finally:
        M.scan_bins, M.kept_markers = keep


def test_no_seed_by_default():
    pick, half, _ = _run()
    assert set(pick) == {"big"} and "seed" in half["L"]


def test_seed_sized_bin_is_a_candidate():
    pick, _, _ = _run(seed_bp=1e6)
    assert set(pick) == {"big", "seed"}


def test_seed_needs_universal_markers():
    pick, _, _ = _run(seed_bp=1e6, seed_min_universal=13)
    assert set(pick) == {"big"}


def test_seed_without_any_regular_host():
    bins_pick, _, _ = _run(seed_bp=1e6, min_universal=50)       # "big" no longer qualifies
    assert set(bins_pick) == {"seed"}
