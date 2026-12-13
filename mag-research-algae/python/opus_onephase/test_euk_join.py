"""euk_join: which pieces rejoin their eukaryote host, and which must not."""
from collections import Counter
from types import SimpleNamespace

import numpy as np

from . import euk_join as J
from . import replicon_filter as RF

N_HALF = 700


def _world(depth_b=15.0, slope_b=14.0, links=400, allelic=False, shared=0, k=40, gc_b=0.50, curved=True, second=False):
    """Host A (400 unitigs, 4 Mb, 100x at 60% GC) and piece B (60 unitigs, 0.6 Mb).  curved: depth follows GC inside
    both, so the trend predicts the gap.  second: another host as large, wired to B as densely."""
    rng = np.random.default_rng(5)
    nA, nB = 400, 60
    nC = nA if second else 0
    n = nA + nB + nC
    A, B, C = np.arange(nA), np.arange(nA, nA + nB), np.arange(nA + nB, n)
    L = np.full(n, 10_000.0)
    gc = np.empty(n)
    gc[A] = rng.uniform(0.52, 0.64, nA)
    gc[B] = gc_b + rng.uniform(-0.05, 0.05, nB)
    gc[C] = rng.uniform(0.52, 0.64, nC)
    dep = 100.0 * np.exp((14.0 if curved else 0.0) * (gc - 0.60))
    dep[B] = depth_b * np.exp(slope_b * (gc[B] - gc_b))
    E = (L / 100.0)[:, None]
    y = np.round(dep[:, None] * E)
    def chain(u):
        p = np.r_[rng.permutation(u), rng.permutation(u), rng.permutation(u)]
        return p[:-1], p[1:]
    pairs = [chain(x) for x in (A, B, C) if len(x)]
    for h in (A, C) if second else (A,):
        pairs.append((rng.choice(h, links), rng.choice(B, links)))
    pe_a, pe_b = (np.concatenate(x) * 2 for x in zip(*pairs))
    none = np.zeros(0, np.int64)
    g = SimpleNamespace(n=n, length=L, gfa_a=none, gfa_b=none, br_a=none, br_b=none, pe_a=pe_a, pe_b=pe_b,
                        pe_w=np.full((len(pe_a), 1), 5.0), bub_v1=B[:20] if allelic else none,
                        bub_v2=A[:20] if allelic else none, degrees=lambda: (np.ones(n), np.ones(n)))
    ctx = SimpleNamespace(g=g, Lu=L, y=y, E=E, mk_u=none, mk_bac=np.zeros(5))
    cand = lambda name, u: RF.Candidate(name, u, np.ones(len(u)), np.zeros(len(u), bool),
                                        contigs=[([], False, "A" * int(L[i])) for i in u])
    cands = {"a": cand("a", A), "b": cand("b", B)}
    mk = {"a": Counter(f"m{i}" for i in range(600)),
          "b": Counter([f"m{i}" for i in range(shared)] + [f"x{i}" for i in range(k - shared)])}
    pick = {"a": "set"}
    if second:
        cands["c"], mk["c"], pick["c"] = cand("c", C), Counter(f"m{i}" for i in range(600)), "set"
    return ctx, cands, gc, (pick, {"set": mk}, {"set": N_HALF})


def _run(monkey=None, require=True, prok_shared=0, **kw):
    ctx, cands, gc, lin = _world(**kw)
    v = np.zeros(5)
    v[:prok_shared] = 1.0
    keep = J._inloop, J.merge_candidates
    J._inloop = lambda *a: (0.0, 0.0, v)
    J.merge_candidates = lambda a, b, **k: RF.Candidate(a.name, np.union1d(a.nodes, b.nodes), np.ones(
        len(a.nodes) + len(b.nodes)), np.zeros(len(a.nodes) + len(b.nodes), bool), contigs=a.contigs + b.contigs)
    try:
        out, log, tag = J.euk_join(ctx, cands, gc, lin, J.EukJoinParams(require_depth_explained=require),
                                   assemble=None, tracer=None)
    finally:
        J._inloop, J.merge_candidates = keep
    return ("b" not in out), next(r for r in log if r["piece"] == "b"), tag


def test_route_p_joins_linked_complement():
    joined, r, tag = _run(depth_b=95.0, slope_b=0.0, curved=False, links=60)
    assert joined and r["route"] == "P" and not tag, r


def test_route_l_joins_gc_biased_piece():
    joined, r, tag = _run(depth_b=100.0 * np.exp(-1.4))
    assert joined and r["route"] == "L" and r["depth_explained"] and not tag, r


def test_route_l_unexplained_depth():
    kw = dict(depth_b=15.0, slope_b=0.0, curved=False)
    joined, r, _ = _run(**kw)
    assert not joined and r["failed"] == "depth_unexplained", r
    joined, r, tag = _run(require=False, **kw)
    assert joined and r["mark"] == "attached, depth-discordant" and len(tag["a"]) == 60, r


def test_marker_free_piece():
    kw = dict(depth_b=95.0, slope_b=0.0, curved=False, k=0)          # 0.6 Mb: needs 20 links per 100 kb
    joined, r, tag = _run(links=200, **kw)
    assert joined and r["mark"] == "attached, marker-free" and not tag, r
    joined, r, _ = _run(links=100, **kw)
    assert not joined and r["failed"] == "links", r


def test_prokaryote_is_no_host():
    ctx, cands, gc, lin = _world(depth_b=95.0, slope_b=0.0, curved=False)
    keep = J._inloop
    J._inloop = lambda *a: (0.0, 0.0, np.ones(60))                   # 60 markers on 4 Mb
    try:
        out, log, _ = J.euk_join(ctx, cands, gc, lin, J.EukJoinParams(), assemble=None, tracer=None)
    finally:
        J._inloop = keep
    assert "b" in out and not log


def test_refusals():
    for want, kw in (("allelic", dict(allelic=True)), ("markers_repeat_host", dict(shared=35)), ("links", dict(links=50)),
                     ("linked_unexplained_marker_poor", dict(k=2)), ("ambiguous_host", dict(depth_b=95.0, slope_b=0.0,
                      curved=False, second=True)), ("prok_markers_shared", dict(prok_shared=3)),
                     ("same_gc", dict(gc_b=0.585))):
        for require in (True, False):
            if want == "ambiguous_host":
                kw = {**kw, "links": 400}
            joined, r, _ = _run(require=require, **kw)
            assert not joined and r["failed"] in (want, "link_specificity" if want == "ambiguous_host" else want), (want, r)
