from types import SimpleNamespace

import numpy as np

from opus_onephase.depth_split import depth_split


def _pop(rng, n, depth, sd=0.12, bp=(2000, 20000)):
    L = rng.integers(bp[0], bp[1], n)
    return np.exp(rng.normal(np.log(depth), sd, n)), L


def test_two_populations_three_fold_apart_are_split():
    # SRR29605941: 24 Mb at ~42x and the alga, 24 Mb at ~154x
    rng = np.random.default_rng(1)
    d1, l1 = _pop(rng, 2200, 42.0)
    d2, l2 = _pop(rng, 2200, 154.0)
    s = depth_split(np.r_[d1, d2], np.r_[l1, l2])
    assert s is not None and 35 < s["lam_lo"] < 50 and 130 < s["lam_hi"] < 180
    assert s["hi"][len(d1):].mean() > 0.99 and s["hi"][:len(d1)].mean() < 0.01


def test_diploid_arms_at_half_depth_stay_whole():
    rng = np.random.default_rng(2)
    d1, l1 = _pop(rng, 2000, 60.0)     # homozygous
    d2, l2 = _pop(rng, 2000, 30.0)     # haplotype arms, ratio 2
    assert depth_split(np.r_[d1, d2], np.r_[l1, l2]) is None


def test_one_population_or_a_small_high_part_stay_whole():
    rng = np.random.default_rng(3)
    d, l = _pop(rng, 4000, 50.0, sd=0.3)
    assert depth_split(d, l) is None
    d2, l2 = _pop(rng, 300, 200.0)     # ~3 Mb of repeats / organelle-like
    assert depth_split(np.r_[d, d2], np.r_[l, l2]) is None


def test_split_by_depth_keeps_the_marker_part_under_the_bin_name(monkeypatch):
    from opus_onephase import run
    rng = np.random.default_rng(4)
    d1, l1 = _pop(rng, 2200, 42.0)
    d2, l2 = _pop(rng, 2200, 154.0)
    n = len(d1) + len(d2)
    g = SimpleNamespace(depth=np.r_[d1, d2][:, None], length=np.r_[l1, l2])
    hi_nodes = set(range(len(d1), n))
    monkeypatch.setattr(run.E, "euk_on", lambda nd, P: True)
    monkeypatch.setattr(run.E, "euk_vec", lambda nd, idx: np.full(60, 1.0 if set(idx.tolist()) <= hi_nodes else 0.0))
    P = run.E.Params()
    idx = np.arange(n)
    cp = np.ones(n, int)
    cp[len(d1):] = 2                    # the engine read the alga as two copies of the merged polymer
    cp[-1] = 2
    g.depth[-1, 0] = 600.0               # a true repeat inside the alga part keeps its 2 copies
    members = {"ns1bin0000": (idx, cp, np.zeros(n))}
    meta = {"ns1bin0000": {"label": 7, "depth": [42.0]}}
    shared = {"ns1bin0000": np.zeros(n, bool)}
    out = run.split_by_depth(g, None, P, members, meta, shared)
    assert len(out) == 1 and out[0]["kept_part"] == "hi"
    assert set(members["ns1bin0000"][0].tolist()) == hi_nodes
    assert set(members["ns1bin0000d"][0].tolist()) == set(range(len(d1)))
    kept_cp = members["ns1bin0000"][1]
    assert kept_cp[:-1].max() == 1 and kept_cp[-1] == 2
    assert meta["ns1bin0000d"]["depth_split_of"] == "ns1bin0000" and meta["ns1bin0000d"]["label"] == 7
    P0 = run.E.Params(depth_split_min_hi_bp=0)
    members2 = {"b": (idx, np.ones(n, int), np.zeros(n))}
    assert run.split_by_depth(g, None, P0, members2, {"b": {"label": 1}}, {"b": np.zeros(n, bool)}) == []
