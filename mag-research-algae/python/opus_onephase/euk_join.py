"""Reattach pieces of one eukaryote genome that the engine left in bins of their own (Params.euk_join, default off).

A piece joins a host by route P (depths agree) or route L (depths disagree, but the piece is wired to this host and to
no other bin, and its markers complement the host's).  A route-L join whose depth gap GC bias does not explain is
marked: its contigs carry readout.DISCORDANT_TAG and the manifest records both depths."""
from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np

from .replicon_filter import Candidate, FilterContext, _cross_links, _inloop, merge_candidates


@dataclass
class EukJoinParams:
    require_depth_explained: bool = True
    max_bp: float = 45e6             # combined size (the eukaryote ceiling in force)
    host_max_bp: Optional[Dict[str, float]] = None  # package 4: a host's own ceiling, when raised; others max_bp
    host_min_bp: float = 3e6
    host_min_markers: int = 20
    host_prok_per_mb: float = 6.0    # more bacterial / archaeal markers than this: the host is a prokaryote
    piece_min_bp: float = 50e3
    other_bin_bp: float = 100e3      # link specificity is read against bins of this size or more
    ps: float = 0.05                 # chance that a marker of the same genome is found in both pieces
    bf_max: float = -3.0             # with >= bf_min_k markers in the piece
    bf_min_k: int = 3
    prok_collide: int = 1
    # (method-tests item 1) a eukaryote piece that agrees in depth and complements the host may share a few
    # bacterial-type markers (organelle-derived copies in the nucleus): up to prok_collide_euk, at a low density
    prok_collide_euk: int = 3
    prok_collide_euk_per_mb: float = 1.0
    # (binner-split, ERR868420) a strong complement may carry more bacterial-type marker hits than
    # prok_collide_euk_per_mb: with depth agreement, >= prok_strong_k eukaryote markers and bf <= prok_strong_bf, up to
    # prok_strong_per_mb is allowed (still under prok_per_mb, the density that makes a bin a prokaryote).  0 turns it off
    prok_strong_k: int = 20
    prok_strong_bf: float = -15.0
    prok_strong_per_mb: float = 4.0
    prok_strong_min_bp: float = 1.0e6  # a smaller piece's density rests on too few markers
    # (binner-split) seed hosts: a genome cut into pieces all smaller than host_min_bp has no host.  The largest such
    # eukaryote bin (>= seed_min_bp, >= host_min_markers, not prokaryote-dense) with no host or larger seed within
    # p_dlam of its depth becomes a host.  0 turns it off
    seed_min_bp: float = 0.0          # off by default (0004): seed hosts await a group-wise design
    seed_sibling_strong: bool = False # a seed's siblings: bacterial-type hits up to prok_strong_per_mb (0003)
    seed_min_universal: int = 8      # universal (eukaryota-set) markers a seed needs; a regular host needs 20
    # (method-tests item 1) link specificity is read against bins that are not themselves pieces of this host:
    # a bin smaller than the host, not a host, at the host's depth (p_dlam), with >= bf_min_k eukaryote markers
    # and no more bacterial markers than prok_collide_euk_per_mb, is a sibling and is skipped
    sibling_skip: bool = True
    # (method-tests item 1, 0002) for a route-P piece, a rival whose depth differs from the piece's by more than this
    # (log ratio; 2.0 is about 7.4x) cannot hold the piece, and its links mostly reflect its depth: skip it too
    rival_max_dlam: float = 2.0
    prok_density_bp: float = 2e6
    prok_per_mb: float = 6.0
    dup_rise: float = 0.02
    # route P
    p_dlam: float = 0.30
    p_links: int = 20
    p_links_poor: int = 30           # pieces with < bf_min_k markers
    p_specific: float = 5.0
    free_links_per_100kb: float = 20.0  # pieces without any lineage marker
    free_specific: float = 10.0
    # route L
    l_links: int = 200
    l_links_per_100kb: float = 50.0
    l_specific: float = 50.0
    l_min_k: int = 5
    l_bf_max: float = -5.0
    l_allelic: float = 0.05
    l_min_dgc: float = 0.02
    # GC explanation
    g_min_unitig: int = 500
    g1_bin_bp: float = 10e3
    g1_cover: float = 0.15
    g1_max: float = 0.45
    g2_max: float = 0.50


def wmedian(v: np.ndarray, w: np.ndarray) -> float:
    o = np.argsort(v, kind="stable")
    return float(v[o][min(np.searchsorted(np.cumsum(w[o]), 0.5 * w.sum()), len(o) - 1)])


def gc_curve(nodes: np.ndarray, gc: np.ndarray, ld: np.ndarray, L: np.ndarray, min_len: int) -> Dict[int, tuple]:
    """2% GC bin -> (length-weighted median log depth, bp)."""
    u = nodes[L[nodes] >= min_len]
    q = np.floor(gc[u] * 50).astype(int)
    return {int(b): (wmedian(ld[u][q == b], L[u][q == b]), float(L[u][q == b].sum())) for b in np.unique(q)}


def neighbourhood_gc(g, gc: np.ndarray) -> np.ndarray:
    """GC of each unitig together with its direct graph neighbours, length-weighted."""
    L = np.asarray(g.length, np.float64)
    a, b = np.asarray(g.gfa_a) >> 1, np.asarray(g.gfa_b) >> 1
    a, b = a[a != b], b[a != b]
    num = gc * L + np.bincount(a, (gc * L)[b], g.n) + np.bincount(b, (gc * L)[a], g.n)
    return num / (L + np.bincount(a, L[b], g.n) + np.bincount(b, L[a], g.n))


def gc_spread(nodes, gc, ld, L, min_len) -> float:
    c = gc_curve(nodes, gc, ld, L, min_len)
    u = nodes[L[nodes] >= min_len]
    if not len(u):
        return math.inf
    return wmedian(np.abs(ld[u] - np.array([c[int(q)][0] for q in np.floor(gc[u] * 50)])), L[u])


def gc_same_depth(A, B, gc, ld, L, jp: EukJoinParams) -> Tuple[bool, dict]:
    """Same GC, same depth: A and B agree in the GC bins they share."""
    ca, cb = (gc_curve(x, gc, ld, L, jp.g_min_unitig) for x in (A, B))
    q = [x for x in ca if x in cb and min(ca[x][1], cb[x][1]) >= jp.g1_bin_bp]
    if not q:
        return False, {"cover": 0.0, "diff": None}
    w = np.array([cb[x][1] for x in q])
    cover = float(w.sum() / sum(v[1] for v in cb.values()))
    diff = wmedian(np.array([abs(ca[x][0] - cb[x][0]) for x in q]), w)
    return cover >= jp.g1_cover and diff <= jp.g1_max, {"cover": round(cover, 3), "diff": round(diff, 3)}


def gc_trend_predicts(g, A, B, gc, ld, L, y, observed: float, jp: EukJoinParams) -> Tuple[bool, dict]:
    """The GC trends inside A and inside B predict the gap between them (piecewise linear, knots every 2% GC; pairs
    across A and B are left out).  A light smoothing carries the curve over thin or empty segments."""
    inA, inB, bub = (np.zeros(g.n, bool) for _ in range(3))
    inA[A], inB[B], bub[g.bub_v1], bub[g.bub_v2] = True, True, True, True
    d0, d1 = g.degrees()
    plain = (np.asarray(d0) <= 1) & (np.asarray(d1) <= 1)

    def pick(p, q, extra):
        s = (extra & (p != q) & ~bub[p] & ~bub[q] & (np.minimum(L[p], L[q]) >= 300) & (np.minimum(y[p], y[q]) >= 5)
             & (np.abs(gc[p] - gc[q]) >= 0.03) & ((inA[p] & inA[q]) | (inB[p] & inB[q])))
        return p[s], q[s]
    p, q = np.asarray(g.pe_a) >> 1, np.asarray(g.pe_b) >> 1
    P, Q = pick(p, q, plain[p] & plain[q] & (np.asarray(g.pe_w).reshape(len(p), -1).sum(1) >= 3))
    if len(P) < 30:
        p, q = np.asarray(g.gfa_a) >> 1, np.asarray(g.gfa_b) >> 1
        P, Q = pick(p, q, np.ones(len(p), bool))
    if len(P) < 30:
        return False, {"pairs": int(len(P)), "predicted": None}
    ma, mb = (float(np.average(gc[x], weights=L[x])) for x in (A, B))
    lo, hi = min(gc[P].min(), gc[Q].min(), ma, mb), max(gc[P].max(), gc[Q].max(), ma, mb)
    kn = np.arange(math.floor(lo * 50) / 50, hi + 0.02, 0.02)
    seg = lambda x: np.clip(np.asarray(x)[:, None] - kn[None, :], 0.0, 0.02)
    X, d = seg(gc[P]) - seg(gc[Q]), ld[P] - ld[Q]
    R = np.diff(np.eye(len(kn)), axis=0) * 0.02
    w = np.ones(len(d))
    for _ in range(50):
        s = np.linalg.lstsq(np.vstack([X * np.sqrt(w)[:, None], R]), np.r_[d * np.sqrt(w), np.zeros(len(R))],
                            rcond=None)[0]
        r = np.abs(d - X @ s)
        w = np.minimum(1.0, max(1.345 * 1.4826 * float(np.median(r)), 1e-3) / np.maximum(r, 1e-9))
    pred = float((seg([mb]) - seg([ma]))[0] @ s)
    return (abs(pred - observed) <= jp.g2_max and pred * observed > 0,
            {"pairs": int(len(P)), "pairs_in_piece": int(inB[P].sum()), "predicted": round(pred, 3)})


def allelic_share(g, A, B, L) -> float:
    """Share of B's bp on a bubble arm whose partner arm is in A."""
    inA, inB = np.zeros(g.n, bool), np.zeros(g.n, bool)
    inA[A], inB[B] = True, True
    v1, v2 = np.asarray(g.bub_v1, np.int64), np.asarray(g.bub_v2, np.int64)
    arm = np.unique(np.r_[v1[inB[v1] & inA[v2]], v2[inB[v2] & inA[v1]]])
    return float(L[arm].sum() / max(L[B].sum(), 1.0))


def marker_bf(k: int, c: int, pd: float, ps: float) -> float:
    """Log evidence that a piece with k markers, c of them also in the host, is another genome (negative: the same)."""
    pd = min(max(pd, 0.001), 0.999)
    return c * math.log(pd / ps) + (k - c) * math.log((1 - pd) / (1 - ps))


def _dup(m: Counter) -> float:
    return sum(n > 1 for n in m.values()) / max(len(m), 1)


def _only(cands, A: str, B: str) -> np.ndarray:
    return np.setdiff1d(cands[B].nodes, cands[A].nodes)


def _depths(ctx: FilterContext, nodes) -> np.ndarray:
    x = np.asarray(nodes)
    return ctx.y[x].sum(0) / np.maximum(ctx.E[x].sum(0), 1e-9)


def _dlam(la: np.ndarray, lb: np.ndarray) -> float:
    s_ok = np.flatnonzero((la > 2.0) | (lb > 2.0))
    r = np.log(np.maximum(lb, 1e-3) / np.maximum(la, 1e-3))
    return float(np.abs(r[s_ok]).max()) if len(s_ok) else 99.0


def siblings_of(ctx: FilterContext, cands: Dict[str, Candidate], A: str, hosts, marks, prok,
                jp: EukJoinParams) -> frozenset:
    """Bins that look like further pieces of host A (see EukJoinParams.sibling_skip)."""
    if not jp.sibling_skip:
        return frozenset()
    la = _depths(ctx, cands[A].nodes)
    # (binner-split 0003) a seed's siblings may carry bacterial-type hits up to the strong-complement density: the
    # pieces of a genome cut into small bins block each other otherwise (ERR868442: 2.8 and 1.7 per Mb)
    seed = cands[A].bp < jp.host_min_bp and jp.seed_sibling_strong
    per_mb = max(jp.prok_collide_euk_per_mb, min(jp.prok_strong_per_mb, jp.prok_per_mb)) if seed \
        else jp.prok_collide_euk_per_mb
    return frozenset(n for n, c in cands.items()
                     if n != A and n not in hosts and c.bp < cands[A].bp and len(marks.get(n, ())) >= jp.bf_min_k
                     and (prok[n] > 0.3).sum() <= per_mb * c.bp / 1e6
                     and _dlam(la, _depths(ctx, c.nodes)) <= jp.p_dlam)


def seed_hosts(ctx: FilterContext, cands: Dict[str, Candidate], pick, marks, prok, hosts, jp: EukJoinParams) -> List[str]:
    """Bins below host_min_bp that act as hosts (see EukJoinParams.seed_min_bp), largest first."""
    if jp.seed_min_bp <= 0:
        return []
    taken = [_depths(ctx, cands[h].nodes) for h in hosts]
    out = []
    for b in sorted((b for b in pick if b in cands and b not in hosts and jp.seed_min_bp <= cands[b].bp < jp.host_min_bp
                     and len(marks[pick[b]][b]) >= jp.host_min_markers
                     and (prok[b] > 0.3).sum() <= jp.host_prok_per_mb * cands[b].bp / 1e6),
                    key=lambda b: (-cands[b].bp, b)):
        lb = _depths(ctx, cands[b].nodes)
        if all(_dlam(t, lb) > jp.p_dlam for t in taken):
            out.append(b)
            taken.append(lb)
    return out


def link_weights(ctx: FilterContext, b) -> np.ndarray:
    """int64[n]: for each unitig outside b, its GFA + PE + bridge edges whose other end is in b (0 inside b).
    For any unitig set a disjoint from b, w[a].sum() == replicon_filter._cross_links(ctx, a, b)."""
    g = ctx.g
    inb = np.zeros(g.n, bool)
    inb[np.asarray(b, np.int64)] = True
    w = np.zeros(g.n, np.int64)
    for ea, eb in ((g.gfa_a, g.gfa_b), (g.pe_a, g.pe_b), (g.br_a, g.br_b)):
        if len(ea):
            ua, ub = np.asarray(ea) >> 1, np.asarray(eb) >> 1
            ba, bb = inb[ua], inb[ub]
            w += np.bincount(ub[ba & ~bb], minlength=g.n) + np.bincount(ua[bb & ~ba], minlength=g.n)
    return w


def evaluate(ctx: FilterContext, cands: Dict[str, Candidate], A: str, B: str, gcs, marks, n_half: int,
             prok, jp: EukJoinParams, siblings: frozenset = frozenset()) -> Optional[dict]:
    """The evidence for joining piece B to host A, its route, and the first condition it fails (None: not linked)."""
    L, a, b = ctx.Lu, np.asarray(cands[A].nodes), _only(cands, A, B)
    if not len(b):
        return None
    w = link_weights(ctx, b)
    links = int(w[np.unique(a)].sum())
    if links < jp.p_links:
        return None
    # links of every other bin to b, from the one edge pass above (was one _cross_links pass per bin)
    to_b = {n: int(w[np.unique(np.asarray(c.nodes))].sum()) for n, c in cands.items()
            if n not in (A, B) and c.bp >= jp.other_bin_bp}
    def _next(skip):
        return max(((v, n) for n, v in to_b.items() if n not in skip), default=(0, None))
    other_all = _next(frozenset())
    other = _next(siblings) if siblings else other_all
    lb_ = _depths(ctx, b)
    far = frozenset(n for n, c in cands.items() if n not in (A, B) and c.bp >= jp.other_bin_bp
                    and _dlam(lb_, _depths(ctx, np.setdiff1d(c.nodes, b))) > jp.rival_max_dlam)
    other_p = _next(siblings | far) if far else other
    la, lb = (ctx.y[x].sum(0) / np.maximum(ctx.E[x].sum(0), 1e-9) for x in (a, b))
    s_ok = np.flatnonzero((la > 2.0) | (lb > 2.0))
    ratio = np.log(np.maximum(lb, 1e-3) / np.maximum(la, 1e-3))
    dl = float(np.abs(ratio[s_ok]).max()) if len(s_ok) else 99.0
    k, c = len(marks[B]), len(set(marks[A]) & set(marks[B]))
    bf = marker_bf(k, c, len(marks[A]) / max(n_half, 1), jp.ps)
    pa, pb = prok[A] > 0.3, prok[B] > 0.3
    ga, gb = (float(np.average(gcs[0][x], weights=L[x])) for x in (a, b))
    bp_b = float(L[b].sum())
    rec = {"host": A, "piece": B, "host_bp": cands[A].bp, "piece_bp": cands[B].bp,
           "depth_host": [round(float(v), 2) for v in la], "depth_piece": [round(float(v), 2) for v in lb],
           "dlam": round(dl, 3), "links": links, "links_next": other[0], "next_bin": other[1],
           "links_next_any": other_all[0], "next_bin_any": other_all[1],
           "siblings_skipped": sorted(siblings & {n for n in cands if n not in (A, B)}),
           "rivals_depth_skipped": sorted(far), "k": k, "c": c,
           "bf": round(bf, 2), "prok_piece": int(pb.sum()), "prok_shared": int((pa & pb).sum()),
           "gc_host": round(ga, 4), "gc_piece": round(gb, 4), "dup_rise": round(_dup(marks[A] + marks[B])
                                                                              - _dup(marks[A]), 4)}
    specific = links / max(other[0], 1)
    specific_p = links / max(other_p[0], 1)
    cs = cands[B].contigs
    both = [("closed_circle", not (len(cs) == 1 and cs[0][1])),
            ("markers_repeat_host", k < jp.bf_min_k or bf <= jp.bf_max),
            ("prok_markers_shared", rec["prok_shared"] <= jp.prok_collide
             or (dl <= jp.p_dlam and k >= jp.bf_min_k and bf <= jp.bf_max and rec["prok_shared"] <= jp.prok_collide_euk
                 and pb.sum() <= jp.prok_collide_euk_per_mb * cands[B].bp / 1e6)
             or (jp.prok_strong_per_mb > 0 and cands[B].bp >= jp.prok_strong_min_bp and dl <= jp.p_dlam and k >= jp.prok_strong_k and bf <= jp.prok_strong_bf
                 and rec["prok_shared"] <= jp.prok_collide_euk
                 and pb.sum() <= min(jp.prok_strong_per_mb, jp.prok_per_mb) * cands[B].bp / 1e6)),
            ("prok_density", cands[B].bp < jp.prok_density_bp or pb.sum() <= jp.prok_per_mb * cands[B].bp / 1e6),
            ("marker_duplication", rec["dup_rise"] <= jp.dup_rise),
            # a host split by the solver (X0 -> X0s0, X0s1) keeps the raised ceiling of the bin it came from
            ("size_ceiling", cands[A].bp + cands[B].bp <= (jp.host_max_bp or {}).get(cands[A].aux.get("root", A),
                                                                                     jp.max_bp))]
    rec["route"] = "P" if dl <= jp.p_dlam else "L"
    if rec["route"] == "P":
        need = jp.p_links if k >= jp.bf_min_k else jp.p_links_poor
        own = [("links", links >= (need if k else max(need, jp.free_links_per_100kb * bp_b / 1e5))),
               ("link_specificity", specific_p >= (jp.p_specific if k else jp.free_specific))]
        rec["links_next_p"], rec["next_bin_p"] = other_p
    else:
        al = allelic_share(ctx.g, a, b, L)
        own = [("links", links >= max(jp.l_links, jp.l_links_per_100kb * bp_b / 1e5)),
               ("link_specificity", specific >= jp.l_specific),
               ("linked_unexplained_marker_poor", k >= jp.l_min_k),
               ("markers_repeat_host", bf <= jp.l_bf_max),
               ("allelic", al <= jp.l_allelic),
               ("same_gc", abs(ga - gb) >= jp.l_min_dgc)]
        rec["allelic_share"] = round(al, 4)
        if all(ok for _, ok in both + own):          # the GC tests only matter for a piece that passes the rest
            lds = [np.log((ctx.y[:, s] + 0.25) / np.maximum(ctx.E[:, s], 1e-9)) for s in s_ok]
            spread = [sum(gc_spread(x, gc, ld, L, jp.g_min_unitig) for x in (a, b) for ld in lds) for gc in gcs]
            gc, ex = gcs[int(np.argmin(spread))], []
            for s, ld in zip(s_ok, lds):
                g1 = gc_same_depth(a, b, gc, ld, L, jp)
                g2 = gc_trend_predicts(ctx.g, a, b, gc, ld, L, ctx.y[:, s], float(ratio[s]), jp)
                ex.append({"sample": int(s), "observed": round(float(ratio[s]), 3), "g1": g1[0], "g2": g2[0],
                           "g1_info": g1[1], "g2_info": g2[1]})
            rec["gc_measure"] = ("own", "neighbourhood")[int(np.argmin(spread))]
            rec["gc_tests"] = ex
            rec["depth_explained"] = all(e["g1"] or e["g2"] for e in ex)
            if jp.require_depth_explained:
                own.append(("depth_unexplained", rec["depth_explained"]))
    rec["failed"] = next((n for n, ok in both + own if not ok), None)
    return rec


def euk_join(ctx: FilterContext, cands: Dict[str, Candidate], gc: np.ndarray, lineage, jp: EukJoinParams, *, assemble,
             tracer, tracer_kw: Optional[dict] = None) -> Tuple[Dict[str, Candidate], List[dict], Dict[str, np.ndarray]]:
    """lineage: euk_markers.lineage_markers() of cands.  Hosts are taken largest first and everything is evaluated
    again after each join.  -> (candidates, records, host -> unitigs attached at an unexplained depth)."""
    pick, half, n_half = lineage
    out, log, tagged = dict(cands), [], {}
    if not pick:
        return out, log, tagged
    marks = {d: dict(m) for d, m in half.items()}
    gcs = (np.asarray(gc, np.float64), neighbourhood_gc(ctx.g, np.asarray(gc, np.float64)))
    prok = {b: _inloop(ctx, np.asarray(c.nodes, np.int64), np.asarray(c.copies, np.float64))[2] for b, c in out.items()}
    while True:
        hosts = sorted((b for b in pick if b in out and out[b].bp >= jp.host_min_bp
                        and len(marks[pick[b]][b]) >= jp.host_min_markers
                        and (prok[b] > 0.3).sum() <= jp.host_prok_per_mb * out[b].bp / 1e6), key=lambda b: (-out[b].bp, b))
        seeds = seed_hosts(ctx, out, pick, marks, prok, hosts, jp)
        hosts = hosts + seeds
        sib = {A: siblings_of(ctx, out, A, set(hosts), marks[pick[A]], prok, jp) for A in hosts}
        recs = [r for A in hosts for B in sorted(out, key=lambda b: (-out[b].bp, b))
                if B != A and jp.piece_min_bp <= out[B].bp <= out[A].bp and B in marks[pick[A]]
                for r in [evaluate(ctx, out, A, B, gcs, marks[pick[A]], n_half[pick[A]], prok, jp, sib[A])]
                if r is not None]
        n_pass = Counter(r["piece"] for r in recs if r["failed"] is None)
        for r in recs:
            if r["failed"] is None and n_pass[r["piece"]] > 1:
                r["failed"] = "ambiguous_host"
        go = next((r for r in recs if r["failed"] is None), None)
        if go is None:
            return out, log + [{**r, "joined": False} for r in recs], tagged
        A, B = go["host"], go["piece"]
        if go["route"] == "L" and not go["depth_explained"]:
            go["mark"] = "attached, depth-discordant"
            tagged[A] = np.union1d(tagged.get(A, np.zeros(0, np.int64)), _only(out, A, B))
        elif go["route"] == "P" and go["k"] == 0:
            go["mark"] = "attached, marker-free"
        if B in tagged:
            tagged[A] = np.union1d(tagged.get(A, np.zeros(0, np.int64)), tagged.pop(B))
        out[A] = merge_candidates(out[A], out[B], assemble=assemble, tracer=tracer, tracer_kw=tracer_kw)
        del out[B]
        prok[A] = prok[A] + prok[B]
        for m in marks.values():
            if A in m and B in m:
                m[A] = m[A] + m[B]
        log.append({**go, "joined": True})
