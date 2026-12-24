"""euk_join: which pieces rejoin their eukaryote host, and which must not."""
from collections import Counter
from types import SimpleNamespace

import numpy as np

from . import euk_join as J
from . import replicon_filter as RF

N_HALF = 700


def _world(depth_b=15.0, slope_b=14.0, links=400, allelic=False, shared=0, k=40, gc_b=0.50, curved=True, second=False,
           sibling=0, sibling_k=6, sibling_depth=100.0):
    """Host A (400 unitigs, 4 Mb, 100x at 60% GC) and piece B (60 unitigs, 0.6 Mb).  curved: depth follows GC inside
    both, so the trend predicts the gap.  second: another host as large, wired to B as densely."""
    rng = np.random.default_rng(5)
    nA, nB = 400, 60
    nC = nA if second else 0
    nS = 30 if sibling else 0                       # sibling: a 0.3 Mb bin at the host's depth, wired to B
    n = nA + nB + nC + nS
    A, B, C = np.arange(nA), np.arange(nA, nA + nB), np.arange(nA + nB, nA + nB + nC)
    S = np.arange(nA + nB + nC, n)
    L = np.full(n, 10_000.0)
    gc = np.empty(n)
    gc[A] = rng.uniform(0.52, 0.64, nA)
    gc[B] = gc_b + rng.uniform(-0.05, 0.05, nB)
    gc[C] = rng.uniform(0.52, 0.64, nC)
    gc[S] = rng.uniform(0.58, 0.62, nS)
    dep = 100.0 * np.exp((14.0 if curved else 0.0) * (gc - 0.60))
    dep[B] = depth_b * np.exp(slope_b * (gc[B] - gc_b))
    dep[S] = sibling_depth
    E = (L / 100.0)[:, None]
    y = np.round(dep[:, None] * E)
    def chain(u):
        p = np.r_[rng.permutation(u), rng.permutation(u), rng.permutation(u)]
        return p[:-1], p[1:]
    pairs = [chain(x) for x in (A, B, C, S) if len(x)]
    for h in (A, C) if second else (A,):
        pairs.append((rng.choice(h, links), rng.choice(B, links)))
    if sibling:
        pairs.append((rng.choice(S, sibling), rng.choice(B, sibling)))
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
    if sibling:
        cands["s"], mk["s"] = cand("s", S), Counter(f"y{i}" for i in range(sibling_k))
    return ctx, cands, gc, (pick, {"set": mk}, {"set": N_HALF})


def _run(monkey=None, require=True, prok_shared=0, jp_kw=None, **kw):
    ctx, cands, gc, lin = _world(**kw)
    v = np.zeros(5)
    v[:prok_shared] = 1.0
    keep = J._inloop, J.merge_candidates
    J._inloop = lambda *a: (0.0, 0.0, v)
    J.merge_candidates = lambda a, b, **k: RF.Candidate(a.name, np.union1d(a.nodes, b.nodes), np.ones(
        len(a.nodes) + len(b.nodes)), np.zeros(len(a.nodes) + len(b.nodes), bool), contigs=a.contigs + b.contigs)
    try:
        out, log, tag = J.euk_join(ctx, cands, gc, lin, J.EukJoinParams(require_depth_explained=require,
                                                                        **(jp_kw or {})),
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


def _split_host_record(host_max_bp):
    """Host 'a' renamed X0s0, a child of the solver's split of bin X0 (aux root X0); host 4 Mb + piece 0.6 Mb
    against a 4.2 Mb default ceiling, the small-scale stand-in for a 60 Mb host and a 1 Mb piece at 45 Mb."""
    ctx, cands, gc, (pick, half, n_half) = _world(depth_b=95.0, slope_b=0.0, curved=False, links=60)
    a = cands.pop("a")
    a.name = "X0s0"
    a.aux["root"] = "X0"
    cands = {"X0s0": a, **cands}
    half = {"set": half["set"]}
    pick = {"X0s0": "set"}
    marks = half["set"]
    marks["X0s0"] = marks.pop("a")
    keep = J._inloop, J.merge_candidates
    J._inloop = lambda *x: (0.0, 0.0, np.zeros(5))
    J.merge_candidates = lambda a, b, **k: RF.Candidate(a.name, np.union1d(a.nodes, b.nodes), np.ones(
        len(a.nodes) + len(b.nodes)), np.zeros(len(a.nodes) + len(b.nodes), bool), contigs=a.contigs + b.contigs)
    try:
        jp = J.EukJoinParams(max_bp=4.2e6, host_max_bp=host_max_bp)
        out, log, _ = J.euk_join(ctx, cands, gc, (pick, half, n_half), jp, assemble=None, tracer=None)
    finally:
        J._inloop, J.merge_candidates = keep
    return ("b" not in out), next(r for r in log if r["piece"] == "b")


def test_split_host_keeps_its_roots_raised_ceiling():
    joined, r = _split_host_record({"X0": 150e6})
    assert r.get("failed") != "size_ceiling", r
    assert joined, r


def test_split_host_without_raised_ceiling_still_capped():
    joined, r = _split_host_record({})
    assert not joined and r["failed"] == "size_ceiling", r


# method-tests item 1 (Chlorella SRR7012748 and Chlamydomonas SRR7526649 controls)

_P = dict(depth_b=95.0, slope_b=0.0, curved=False, links=60)


def test_shared_prok_markers_tolerated_in_depth_agreeing_complement():
    # Chlamydomonas: a 7.9 Mb piece at the host's depth, bf -6.7, sharing 2 bacterial-type markers with the host.
    # Here a 0.6 Mb piece, so the density limit is raised to keep 2 markers under it.
    joined, r, _ = _run(prok_shared=2, jp_kw=dict(prok_collide_euk_per_mb=4.0), **_P)
    assert joined and r["route"] == "P", r
    joined, r, _ = _run(prok_shared=2, jp_kw=dict(prok_collide_euk_per_mb=4.0, prok_collide_euk=1), **_P)
    assert not joined and r["failed"] == "prok_markers_shared", r


def test_shared_prok_markers_still_refused_when_dense_or_depth_disagrees():
    joined, r, _ = _run(prok_shared=2, **_P)                       # 2 markers on 0.6 Mb: over 1 per Mb
    assert not joined and r["failed"] == "prok_markers_shared", r
    joined, r, _ = _run(prok_shared=2, jp_kw=dict(prok_collide_euk_per_mb=4.0), depth_b=15.0, slope_b=0.0,
                        curved=False)                              # route L: no tolerance
    assert not joined and r["failed"] == "prok_markers_shared", r


def test_sibling_piece_does_not_spoil_link_specificity():
    # Chlorella: ns1bin0003 had 624 links to the host and 224 to ns1bin0013, another high-GC piece at the host's depth
    joined, r, _ = _run(sibling=40, **_P)
    assert joined and r["next_bin_any"] == "s" and "s" in r["siblings_skipped"], r
    joined, r, _ = _run(sibling=40, jp_kw=dict(sibling_skip=False), **_P)
    assert not joined and r["failed"] == "link_specificity", r


def test_marker_poor_bin_is_no_sibling():
    joined, r, _ = _run(sibling=40, sibling_k=2, **_P)             # under bf_min_k eukaryote markers
    assert not joined and r["failed"] == "link_specificity" and not r["siblings_skipped"], r


def test_deep_rival_links_ignored_for_route_p():
    # Chlorella after 0001: 624 links to the host, 137 to ns1bin0005, a bacterium at 1,478x (piece 32x)
    joined, r, _ = _run(sibling=40, sibling_k=0, sibling_depth=4000.0, **_P)
    assert joined and r["rivals_depth_skipped"] == ["s"], r
    joined, r, _ = _run(sibling=40, sibling_k=0, sibling_depth=4000.0, jp_kw=dict(rival_max_dlam=99.0), **_P)
    assert not joined and r["failed"] == "link_specificity", r


def test_rival_at_piece_depth_still_counts():
    joined, r, _ = _run(sibling=40, sibling_k=0, sibling_depth=100.0, **_P)
    assert not joined and r["failed"] == "link_specificity" and not r["rivals_depth_skipped"], r


# binner-split (ERR868420): ns1bin0004, 2.38 Mb at the host's depth, bf -25.6, k 78, 8 bacterial-type hits, 2 shared

def test_strong_complement_tolerates_denser_prok_hits():
    kw = dict(prok_shared=2, jp_kw=dict(prok_strong_min_bp=0.5e6), **_P)     # 2 on 0.6 Mb = 3.3 per Mb, bf about -75
    joined, r, _ = _run(**kw)
    assert joined and r["route"] == "P", r
    for off in (dict(prok_strong_per_mb=0.0), dict(prok_strong_bf=-200.0), dict(prok_strong_k=50),
                dict(prok_strong_per_mb=3.0)):
        joined, r, _ = _run(prok_shared=2, jp_kw=dict(prok_strong_min_bp=0.5e6, **off), **_P)
        assert not joined and r["failed"] == "prok_markers_shared", (off, r)


def test_strong_complement_needs_depth_agreement():
    joined, r, _ = _run(prok_shared=2, jp_kw=dict(prok_strong_min_bp=0.5e6), depth_b=15.0, slope_b=0.0, curved=False)
    assert not joined and r["failed"] == "prok_markers_shared", r


def test_seed_host_when_every_piece_is_small():
    # ERR868420 alga B: seven bins of 0.5 to 1.8 Mb, none of them 3 Mb.  Here host a is 4 Mb, under a 5 Mb host_min_bp
    joined, r, _ = _run(jp_kw=dict(host_min_bp=5e6, seed_min_bp=1e6), **_P)
    assert joined and r["host"] == "a", r
    try:
        _run(jp_kw=dict(host_min_bp=5e6), **_P)
        raise AssertionError("a record without a host")
    except StopIteration:                                             # no host, nothing tried
        pass


def test_one_seed_per_depth():
    # two seed-sized bins at one depth: only the larger (then by name) is a host, the other stays a rival
    joined, r, _ = _run(second=True, jp_kw=dict(host_min_bp=5e6, seed_min_bp=1e6), **_P)
    assert not joined and r["host"] == "a" and r["failed"] == "link_specificity", r


def test_seed_sibling_tolerates_strong_density():
    # ERR868442: seed 0001 (2.4 Mb); pieces 0003 and 0004 each the other's strongest rival, at 2.8 and 1.7 bacterial-
    # type hits per Mb.  Here a 4 Mb seed (host_min_bp 5 Mb), a 0.3 Mb sibling wired to b, 1 shared hit (3.3 per Mb)
    kw = dict(sibling=40, prok_shared=1, **_P)
    joined, r, _ = _run(jp_kw=dict(host_min_bp=5e6, seed_min_bp=1e6, seed_sibling_strong=True), **kw)
    assert joined and "s" in r["siblings_skipped"], r
    joined, r, _ = _run(jp_kw=dict(host_min_bp=5e6, seed_min_bp=1e6, seed_sibling_strong=False), **kw)
    assert not joined and r["failed"] == "link_specificity", r
    joined, r, _ = _run(**kw)                                         # a regular host keeps the 1 per Mb sibling limit
    assert not joined and r["failed"] == "link_specificity", r


def test_link_weights_match_cross_links():
    # euk_join evaluate counts links from one edge pass per piece (SRR6470674 profile: 337,672 _cross_links calls)
    rng = np.random.default_rng(11)
    for trial in range(20):
        n, m = 300, 2000
        ea, eb = rng.integers(0, 2 * n, m), rng.integers(0, 2 * n, m)       # oriented ends, self-loops included
        none = np.zeros(0, np.int64)
        g = SimpleNamespace(n=n, gfa_a=ea[:700], gfa_b=eb[:700], pe_a=ea[700:1600], pe_b=eb[700:1600],
                            br_a=ea[1600:] if trial % 2 else none, br_b=eb[1600:] if trial % 2 else none)
        ctx = SimpleNamespace(g=g)
        b = np.unique(rng.integers(0, n, 60))
        w = J.link_weights(ctx, b)
        assert (w[b] == 0).all()
        for _ in range(10):
            a = rng.integers(0, n, rng.integers(1, 120))                        # duplicates and overlap with b
            a = np.setdiff1d(a, b)
            assert int(w[np.unique(a)].sum()) == RF._cross_links(ctx, a, b)
