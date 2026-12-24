"""Split a polymer that holds two depth populations (c-depth-split).

A eukaryote bin can merge a large low-depth part with the alga at several times that depth
(SRR29605941 / SRR29605940, C. merolae at 3-4x the bin's median). The walk tracer reads the
polymer's flow scale lam as the median depth of its long unitigs, so the alga's unitigs look
like 2-3 copies and are spelled twice. Splitting the polymer by depth before the walks gives
each part its own lam.

The split is a length-weighted two-class threshold (Otsu) on log depth. It is used only when
the high class holds >= min_hi_bp, the low class >= min_lo_bp, and the two classes' weighted
median depths differ by >= min_ratio. A diploid's haplotype arms sit at half the homozygous
depth (ratio 2), so min_ratio defaults to 2.5 to leave them whole.
"""
from __future__ import annotations

from typing import Optional

import numpy as np


def _wmedian(x: np.ndarray, w: np.ndarray) -> float:
    o = np.argsort(x, kind="stable")
    c = np.cumsum(w[o])
    return float(x[o][np.searchsorted(c, c[-1] / 2.0)])


def depth_split(depth, length, *, min_hi_bp: float = 10e6, min_lo_bp: float = 5e6,
                min_ratio: float = 2.5, min_unitig_bp: int = 1000) -> Optional[dict]:
    """-> {"hi": bool mask over the unitigs, "cut", "lam_lo", "lam_hi", "hi_bp", "lo_bp"} or None (no split).
    Unitigs shorter than min_unitig_bp do not shape the threshold but are assigned by it."""
    d = np.asarray(depth, np.float64)
    L = np.asarray(length, np.float64)
    use = (L >= min_unitig_bp) & (d > 0)
    if use.sum() < 10:
        return None
    x, w = np.log(d[use]), L[use]
    o = np.argsort(x, kind="stable")
    x, w = x[o], w[o]
    cw = np.cumsum(w)
    cwx = np.cumsum(w * x)
    W, WX = cw[-1], cwx[-1]
    w0, w1 = cw[:-1], W - cw[:-1]
    ok = (w0 > 0) & (w1 > 0)
    m0 = np.where(ok, cwx[:-1] / np.maximum(w0, 1e-12), 0)
    m1 = np.where(ok, (WX - cwx[:-1]) / np.maximum(w1, 1e-12), 0)
    between = np.where(ok, w0 * w1 * (m0 - m1) ** 2, -1)
    i = int(np.argmax(between))
    cut = float(np.exp((x[i] + x[i + 1]) / 2.0))
    hi = d >= cut
    lo_u, hi_u = use & ~hi, use & hi
    if not lo_u.any() or not hi_u.any():
        return None
    lam_lo, lam_hi = _wmedian(d[lo_u], L[lo_u]), _wmedian(d[hi_u], L[hi_u])
    hi_bp, lo_bp = float(L[hi].sum()), float(L[~hi].sum())
    if hi_bp < min_hi_bp or lo_bp < min_lo_bp or lam_hi < min_ratio * lam_lo:
        return None
    return {"hi": hi, "cut": round(cut, 2), "lam_lo": round(lam_lo, 2), "lam_hi": round(lam_hi, 2),
            "hi_bp": int(hi_bp), "lo_bp": int(lo_bp)}
