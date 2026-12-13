"""GC-bias correction of the depth exposure (Params.gc_exposure_correct)."""
from types import SimpleNamespace

import numpy as np

from . import engine as E

SLOPE = 12.0


def _case(slope):
    """400 unitigs of one genome on a PE chain, GC alternating 0.48 / 0.60, two samples with depth ~ exp(slope * gc)."""
    rng = np.random.default_rng(3)
    n = 400
    gc = np.where(np.arange(n) % 2 == 0, 0.48, 0.60) + rng.uniform(-0.01, 0.01, n)
    Lu = np.full(n, 5000.0)
    Ex = np.repeat(Lu[:, None] / 150.0, 2, 1)
    y = rng.poisson(Ex * np.array([60.0, 30.0]) * np.exp(slope * (gc - 0.54))[:, None]).astype(np.float64)
    a = np.arange(n - 1)
    none = np.zeros(0, np.int64)
    g = SimpleNamespace(n=n, S=2, k=119, bub_v1=none, bub_v2=none, gfa_a=none, gfa_b=none, pe_a=2 * a + 1,
                        pe_b=2 * (a + 1), pe_w=np.full((n - 1, 2), 5.0), degrees=lambda: (np.ones(n), np.ones(n)))
    return g, SimpleNamespace(gc=gc), Lu, y, Ex


def _cost(y, Ex, Lu, hi, P):
    """Merge depth cost of the low-GC half against the high-GC half."""
    SY, SE = np.array([y[hi].sum(0), y[~hi].sum(0)]), np.array([Ex[hi].sum(0), Ex[~hi].sum(0)])
    NS, BP = np.array([hi.sum(), (~hi).sum()], float), np.array([Lu[hi].sum(), Lu[~hi].sum()])
    one = np.zeros(1, np.int64)
    return float(E._merge_depth_cost(one, one + 1, SY, SE, NS, BP, np.full(2, 0.5), P.alpha, P.sys_depth ** 2,
                                     P.depth_neff_cap, np.full(1, 1e3), False, np.zeros(1))[0])


def test_gc_exposure_correction():
    g, f, Lu, y, Ex = _case(SLOPE)
    hi = f.gc > 0.54
    on = E.Params(gc_slope_cap=20.0, gc_exposure_correct=True)
    _, gc_u, slope, info = E._calibrate_depth_uncert(g, f, Lu, y, Ex, on)
    assert np.all(np.abs(slope - SLOPE) < 1.0), slope
    assert all(r[1] >= 30 for r in info["depth_gc_fit"])
    scale, bar = E._gc_escale(Ex, gc_u, slope, on)
    assert np.all(bar == 0.0)
    raw, cor = _cost(y, Ex, Lu, hi, on), _cost(y, Ex * scale, Lu, hi, on)
    assert raw > 50.0 and cor < 5.0, (raw, cor)


def test_gc_exposure_off_and_flat():
    g, f, Lu, y, Ex = _case(SLOPE)
    _, gc_u, slope, _ = E._calibrate_depth_uncert(g, f, Lu, y, Ex, E.Params())
    assert np.all(slope == 3.0)                                    # the original clip is the default
    scale, bar = E._gc_escale(Ex, gc_u, slope, E.Params())
    assert scale is None and bar is slope
    on = E.Params(gc_slope_cap=20.0, gc_exposure_correct=True)
    g, f, Lu, y, Ex = _case(0.0)                                   # an unbiased library stays untouched
    _, gc_u, slope, _ = E._calibrate_depth_uncert(g, f, Lu, y, Ex, on)
    assert E._gc_escale(Ex, gc_u, slope, on)[0] is None
