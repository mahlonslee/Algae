"""The check itself: contig classes, decontamination, completeness, chimera,
host veto, algal identity and tier, for one bin."""

from __future__ import annotations

import re

from dataclasses import dataclass, field

from .params import MITO_PROK_CLADES, PLASTID_PROK_CLADES, Params
from .readers import Contig, HostKmerHit, MarkerTable, TiaraCall
from .taxonomy import RANKS
from .votes import ContigVote

NUCLEAR_KEEP = ("eukaryote", "unknown")
CATEGORIES = ("eukaryote", "unknown", "plastid", "mitochondrion", "prokaryote", "host", "foreign_eukaryote", "short")


@dataclass
class ContigCall:
    contig: Contig
    category: str
    reason: str
    tiara: TiaraCall | None = None
    vote: ContigVote | None = None
    depth: float | None = None
    host_kmer: HostKmerHit | None = None
    host_conflict: bool = False     # matches a host genome, but its genes vote for an algal lineage


@dataclass
class BinResult:
    name: str
    calls: list = field(default_factory=list)
    summary: dict = field(default_factory=dict)

    def contigs(self, *categories):
        return [c.contig for c in self.calls if c.category in categories]


# --------------------------------------------------------------------------- helpers

def weighted_median(values_weights) -> float | None:
    pairs = sorted((v, w) for v, w in values_weights if v is not None and w > 0)
    if not pairs:
        return None
    total = sum(w for _, w in pairs)
    acc = 0.0
    for v, w in pairs:
        acc += w
        if acc >= total / 2:
            return v
    return pairs[-1][0]


def _domain(vote: ContigVote | None, params: Params) -> str | None:
    if vote is None or vote.n_loci < params.min_loci_for_call:
        return None
    return vote.lineage.at("domain")


# --------------------------------------------------------------------------- stage 1: contig classes

def classify_contigs(contigs, tiara, votes, depths, circular_ids, params: Params, host_screen=None):
    calls: list[ContigCall] = []
    host_screen = host_screen or {}
    for c in contigs:
        depth = depths.get(c.id, c.depth)
        calls.append(ContigCall(c, "", "", tiara.get(c.id), votes.get(c.id), depth, host_screen.get(c.id)))
        if c.id in circular_ids:
            c.circular = True

    # provisional nuclear depth: contigs not labelled prokaryote, organelle or host by any source
    def provisional(call):
        t = call.tiara.first if call.tiara else ""
        d = _domain(call.vote, params)
        return (t not in ("organelle", "bacteria", "archaea", "prokarya") and d not in ("Bacteria", "Archaea")
                and not (_host_kmer_match(call, params)
                         and not (params.host_kmer_algal_guard and _votes_algal(call.vote, params))))
    nuclear_depth = weighted_median((k.depth, k.contig.length) for k in calls if provisional(k))
    if nuclear_depth is None:
        nuclear_depth = weighted_median((k.depth, k.contig.length) for k in calls)

    for call in calls:
        call.category, call.reason = _classify_one(call, nuclear_depth, params)
    return calls, nuclear_depth


def _host_kmer_match(call: ContigCall, params: Params) -> bool:
    h = call.host_kmer
    return (h is not None and h.hits >= params.host_kmer_min_hits
            and h.containment >= params.host_kmer_min_containment)


def _votes_algal(v, params: Params) -> bool:
    if v is None or v.n_loci < params.min_loci_for_call:
        return False
    frac, _ = v.clade_support(params.algal_clades)
    return frac >= params.contig_majority


def _classify_one(call: ContigCall, nuclear_depth, params: Params) -> tuple[str, str]:
    c, t, v = call.contig, call.tiara, call.vote
    if c.length < params.min_contig_len:
        return "short", f"< {params.min_contig_len} bp"

    # host by nucleotide match to a host reference genome. Before the organelle
    # rules: the host's mitochondrion (and a host plant's plastid) is in its
    # reference assembly and must not be kept as the alga's organelle.
    if _host_kmer_match(call, params):
        h = call.host_kmer
        if params.host_kmer_algal_guard and _votes_algal(v, params):
            call.host_conflict = True       # classified below as usual, and flagged
        else:
            return "host", (f"matches host genome {h.host}: {h.hits}/{h.sampled} sampled k-mers "
                            f"({h.containment:.0%})")
    t1 = t.first if t else None
    t2 = t.second if t else None
    domain = _domain(v, params)
    deep = (call.depth is not None and nuclear_depth
            and call.depth >= params.organelle_depth_ratio * nuclear_depth)

    # organelles first, so that cyanobacteria-like plastid contigs and
    # alphaproteobacteria-like mitochondrial contigs are not purged as bacteria
    if v is not None:
        frac, kind = v.organelle_support()
        # one or two organelle-like loci on a contig Tiara calls nuclear are
        # more likely NUPTs/NUMTs or nuclear paralogs than an organelle contig
        tiara_nuclear = t1 in ("eukarya", "eukaryote") and not (deep or c.circular)
        if kind and frac >= params.organelle_vote_fraction and not tiara_nuclear:
            return kind, f"{frac:.0%} of votes hit {kind}-encoded proteins"
    if t1 == "organelle" and t2 in ("plastid", "mitochondrion"):
        return t2, f"Tiara {t2}"
    if v is not None and domain in ("Bacteria", None):
        pf, _ = v.clade_support(PLASTID_PROK_CLADES)
        mf, _ = v.clade_support(MITO_PROK_CLADES)
        if (deep or c.circular) and max(pf, mf) >= params.contig_majority:
            kind = "plastid" if pf >= mf else "mitochondrion"
            why = "circular" if c.circular else f"depth {call.depth:.0f}x vs nuclear {nuclear_depth:.0f}x"
            return kind, f"{'cyanobacteria' if kind == 'plastid' else 'alphaproteobacteria'}-like votes, {why}"
    if t1 == "organelle" and (deep or c.circular):
        return "plastid" if t2 != "mitochondrion" else "mitochondrion", "Tiara organelle (type unknown), deep or circular"

    # host (stage 1 of the host veto)
    if v is not None and v.n_loci >= params.min_loci_for_call:
        frac, pid = v.clade_support(params.host_clades)
        if frac >= params.host_min_fraction and pid is not None and pid >= params.host_min_pident:
            clade = v.lineage.has_clade(params.host_clades) or "host"
            return "host", f"{frac:.0%} of votes in {clade}, median identity {pid:.0f}%"

    # prokaryotes
    if domain in ("Bacteria", "Archaea"):
        if t1 == "eukarya":
            return "unknown", f"votes say {domain}, Tiara says eukarya"
        return "prokaryote", f"votes: {v.lineage.deepest()}"
    if t1 in ("bacteria", "archaea", "prokarya") and domain != "Eukaryota":
        return "prokaryote", f"Tiara {t1}"

    if domain == "Eukaryota" or t1 == "eukarya":
        src = "votes" if domain == "Eukaryota" else "Tiara"
        return "eukaryote", f"{src}: eukaryote"
    return "unknown", "no confident label"


# --------------------------------------------------------------------------- completeness

_REGION_SUFFIX = re.compile(r"^(.*):\d+-\d+$")


def resolve_hit_contig(raw: str, known) -> str:
    """BUSCO 5+ genome mode (MetaEuk) writes the Sequence column as
    contig:start-end. Map such ids back to the bin's contig id."""
    if raw in known:
        return raw
    m = _REGION_SUFFIX.match(raw)
    if m and m.group(1) in known:
        return m.group(1)
    return raw


def completeness(table: MarkerTable | None, calls, nuclear_depth, keep_categories, params: Params,
                 subset: set | None = None, chimera_rank: str = "phylum") -> dict:
    if table is None or not table.markers:
        return {"markers_total": 0}
    by_id = {k.contig.id: k for k in calls}
    keep = {k.contig.id for k in calls if k.category in keep_categories}
    markers = table.markers if subset is None else (table.markers & subset)
    n = len(markers)
    complete: dict[str, set] = {}
    fragmented: set[str] = set()
    on_bin = 0
    for h in table.hits:
        contig = resolve_hit_contig(h.contig, by_id)
        if contig in by_id:
            on_bin += 1
        if h.marker not in markers or contig not in keep:
            continue
        if h.complete:
            complete.setdefault(h.marker, set()).add((contig, h.start, h.end))
        else:
            fragmented.add(h.marker)
    single = sum(1 for s in complete.values() if len(s) == 1)
    dup_markers = [m for m, s in complete.items() if len(s) > 1]
    haplotig = cross = 0
    for m in dup_markers:
        contigs = {cid for cid, _, _ in complete[m]}
        depths = [by_id[cid].depth for cid in contigs]
        if (nuclear_depth and all(d is not None for d in depths)
                and all(d <= params.haplotig_depth_max * nuclear_depth for d in depths)):
            haplotig += 1
        names = {by_id[cid].vote.lineage.at(chimera_rank) for cid in contigs
                 if by_id[cid].vote is not None and by_id[cid].vote.lineage.at(chimera_rank)}
        if len(names) > 1:
            cross += 1
    dup = len(dup_markers)
    frag = len(fragmented - set(complete))
    eff_dup = dup - haplotig if params.ploidy_aware else dup
    pct = lambda x: round(100.0 * x / n, 2) if n else 0.0
    comp = pct(single + dup)
    return {
        "markers_total": n,
        "single": single,
        "duplicated": dup,
        "fragmented": frag,
        "missing": n - single - dup - frag,
        "completeness": comp,
        "duplication": pct(dup),
        "duplication_haplotig_like": pct(haplotig),
        "duplication_cross_taxon": pct(cross),
        "duplication_effective": pct(eff_dup),
        "fragmented_pct": pct(frag),
        "strict_score": round(comp - 5 * pct(eff_dup), 2),
        "hits_total": len(table.hits),
        "hits_on_bin": on_bin,
    }


# --------------------------------------------------------------------------- chimera

def chimera(calls, params: Params) -> dict:
    """GUNC-like clade separation on the retained nuclear contigs: at each
    rank, the share of taxonomically assigned bp that falls outside the
    dominant clade. Unassigned contigs (most of a novel alga) are neutral."""
    nuclear = [k for k in calls if k.category in NUCLEAR_KEEP]
    total_bp = sum(k.contig.length for k in nuclear) or 1
    per_rank = {}
    status = "pass"
    reasons = []
    for rank in RANKS[:4]:
        tally: dict[str, int] = {}
        for k in nuclear:
            if k.vote is None or k.vote.n_loci < params.min_loci_for_call:
                continue
            name = k.vote.lineage.at(rank)
            if name:
                tally[name] = tally.get(name, 0) + k.contig.length
        assigned = sum(tally.values())
        if not tally:
            per_rank[rank] = {"assigned_fraction": 0.0}
            continue
        dominant = max(sorted(tally), key=tally.get)
        foreign_bp = assigned - tally[dominant]
        foreign = foreign_bp / assigned
        per_rank[rank] = {
            "dominant": dominant,
            "assigned_fraction": round(assigned / total_bp, 4),
            "foreign_fraction": round(foreign, 4),
            "foreign_bp": foreign_bp,
            "others": {k: v for k, v in sorted(tally.items(), key=lambda kv: -kv[1]) if k != dominant},
        }
        if foreign_bp < params.min_foreign_bp:
            continue
        if rank in params.chimera_ranks and foreign > params.max_foreign_fraction:
            status = "fail"
            reasons.append(f"{foreign:.1%} of assigned bp outside {dominant} at {rank}")
        elif rank in params.warn_ranks and foreign > params.warn_foreign_fraction and status == "pass":
            status = "warn"
            reasons.append(f"{foreign:.1%} of assigned bp outside {dominant} at {rank}")
    top_rank = params.chimera_ranks[-1] if params.chimera_ranks else "phylum"
    if per_rank.get(top_rank, {}).get("assigned_fraction", 0.0) < params.min_assigned_fraction and status == "pass":
        status = "not_assessable"
        reasons.append(f"under {params.min_assigned_fraction:.0%} of bp assigned at {top_rank}")
    return {"status": status, "reasons": reasons, "ranks": per_rank}


def purge_foreign(calls, chim: dict, params: Params) -> int:
    """Optional: move eukaryote contigs that disagree with the dominant clade
    at the deepest checked rank out of the nuclear bin."""
    moved = 0
    for rank in reversed(params.chimera_ranks):
        info = chim["ranks"].get(rank, {})
        dominant = info.get("dominant")
        if not dominant:
            continue
        for k in calls:
            if (k.category in NUCLEAR_KEEP and k.vote is not None
                    and k.vote.n_loci >= params.min_loci_for_call
                    and k.vote.lineage.at(rank) not in (None, dominant)):
                k.category, k.reason = "foreign_eukaryote", f"{k.vote.lineage.at(rank)} vs bin {dominant} at {rank}"
                moved += 1
        break
    return moved


# --------------------------------------------------------------------------- whole bin

def evaluate_bin(name, contigs, *, tiara=None, votes=None, depths=None, circular_ids=None,
                 markers: MarkerTable | None = None, marker_subset=None, rrna=None,
                 host_screen=None, params: Params | None = None) -> BinResult:
    params = params or Params()
    tiara, votes, depths = tiara or {}, votes or {}, depths or {}
    circular_ids, rrna = circular_ids or set(), rrna or {}
    calls, nuclear_depth = classify_contigs(contigs, tiara, votes, depths, circular_ids, params, host_screen)
    result = BinResult(name, calls)

    bp = lambda cats: sum(k.contig.length for k in calls if k.category in cats)
    input_bp = sum(k.contig.length for k in calls) or 1
    chim = chimera(calls, params)
    purged = purge_foreign(calls, chim, params) if params.purge_foreign_eukaryotes and chim["status"] == "fail" else 0
    if purged:
        chim = chimera(calls, params)
        chim["purged_contigs"] = purged

    comp = completeness(markers, calls, nuclear_depth, NUCLEAR_KEEP, params, marker_subset,
                        params.chimera_ranks[-1] if params.chimera_ranks else "phylum")
    comp_before = completeness(markers, calls, nuclear_depth, CATEGORIES, params, marker_subset)

    nuclear_bp = bp(NUCLEAR_KEEP)
    euk_bp, unk_bp = bp(("eukaryote",)), bp(("unknown",))
    labelled = sum(1 for k in calls if (k.tiara or k.vote))
    prok_bp = bp(("prokaryote",))
    # is this a eukaryote bin at all? eukaryote-labelled bp against
    # prokaryote-labelled bp of the input (unlabelled contigs are neutral)
    euk_fraction = euk_bp / (euk_bp + prok_bp) if (euk_bp + prok_bp) else 0.0
    host_bp = bp(("host",))
    host_kmer_bp = sum(k.contig.length for k in calls
                       if k.category == "host" and _host_kmer_match(k, params) and not k.host_conflict)

    # stage 2 of the host veto: the bin as a whole
    veto = None
    flags: list = []
    if host_bp / input_bp >= params.host_bin_veto_fraction:
        veto = f"{host_bp / input_bp:.0%} of the bin is host DNA"
    else:
        hit = next((c for c in params.host_clades if c in _dominant_clades(calls, params)), None)
        if hit:
            pid = _clade_identity(calls, [hit], params)
            if pid is not None and pid >= params.host_min_pident:
                veto = f"remaining nuclear contigs are dominated by {hit} (median identity {pid:.0f}%)"
            else:
                flags.append(f"dominated by {hit} at low identity: divergent host or a "
                             "close relative (for example a streptophyte alga); check by hand")

    conflicts = [k for k in calls if k.host_conflict]
    if conflicts:
        names = sorted({k.host_kmer.host for k in conflicts})
        flags.append(f"host_reference_conflict: {len(conflicts)} contig(s), "
                     f"{sum(k.contig.length for k in conflicts):,} bp, match host genome "
                     f"{', '.join(names)} but their genes vote for an algal lineage; kept. "
                     "The host reference may contain algal (symbiont) sequence")

    if comp.get("duplicated") and comp.get("duplication_cross_taxon", 0) >= params.two_eukaryote_cross_taxon_dup:
        flags.append("may_hold_two_eukaryotes: duplicated markers sit on contigs of different taxa")
    if comp.get("hits_total") and not comp.get("hits_on_bin"):
        flags.append("marker_table_mismatch: the marker table has hits but none on this bin's "
                     "contigs; it probably belongs to another bin")
    if chim["status"] == "warn":
        flags.append("chimera warning: " + "; ".join(chim["reasons"]))

    plastid_bp, mito_bp = bp(("plastid",)), bp(("mitochondrion",))
    lineage_algal = _lineage_is_algal(calls, params)
    nuclear_ids = {k.contig.id for k in calls if k.category in NUCLEAR_KEEP}
    rrna_nuclear = sorted({t for cid in nuclear_ids for t in rrna.get(cid, ()) if t in ("18S", "28S", "5.8S")})

    if plastid_bp >= params.min_organelle_bp and lineage_algal:
        alga = "alga"
    elif lineage_algal:
        alga = "algal_lineage_no_plastid"
    elif plastid_bp >= params.min_organelle_bp:
        alga = "plastid_bearing_unplaced"
    elif chim["ranks"].get("phylum", {}).get("dominant"):
        alga = "not_algal"
    else:
        alga = "undetermined"

    reasons = []
    if veto:
        reasons.append("host veto: " + veto)
    if labelled == 0 or (euk_bp + prok_bp) == 0:
        reasons.append("no eukaryote or prokaryote labels: eukaryote status unconfirmed")
    elif euk_fraction < params.min_eukaryote_fraction:
        reasons.append(f"only {euk_fraction:.0%} of labelled bp is eukaryotic: not a eukaryote bin")
    if chim["status"] == "fail":
        reasons.append("chimera: " + "; ".join(chim["reasons"]))

    c = comp.get("completeness")
    d = comp.get("duplication_effective")
    if reasons:
        tier = "rejected"
    elif c is None:
        tier = "unscored"
        reasons.append("no marker table")
    elif c >= params.hq_completeness and d < params.hq_duplication and (rrna_nuclear or not params.hq_requires_rrna):
        tier = "HQ"
    elif c >= params.mq_completeness and d <= params.mq_duplication:
        tier = "MQ"
        if c >= params.hq_completeness and d < params.hq_duplication:
            reasons.append("HQ markers, but no nuclear 18S/28S found")
    else:
        tier = "LQ"
        reasons.append(f"completeness {c}% / duplication {d}% below MQ")

    result.summary = {
        "bin": name,
        "tier": tier,
        "reasons": reasons,
        "alga_call": alga,
        "input_bp": input_bp,
        "nuclear_bp": nuclear_bp,
        "nuclear_contigs": len(nuclear_ids),
        "eukaryote_bp": euk_bp,
        "unknown_bp": unk_bp,
        "eukaryote_fraction": round(euk_fraction, 4),
        "nuclear_depth": nuclear_depth,
        "removed_prokaryote_bp": prok_bp,
        "removed_host_bp": host_bp,
        "removed_host_kmer_bp": host_kmer_bp,
        "removed_foreign_eukaryote_bp": bp(("foreign_eukaryote",)),
        "removed_short_bp": bp(("short",)),
        "plastid_bp": plastid_bp,
        "plastid_contigs": sum(1 for k in calls if k.category == "plastid"),
        "plastid_circular": any(k.contig.circular for k in calls if k.category == "plastid"),
        "mitochondrion_bp": mito_bp,
        "mitochondrion_contigs": sum(1 for k in calls if k.category == "mitochondrion"),
        "mitochondrion_circular": any(k.contig.circular for k in calls if k.category == "mitochondrion"),
        "nuclear_rrna": rrna_nuclear,
        "host_veto": veto,
        "flags": flags,
        "chimera": chim,
        "markers": comp,
        "markers_before_cleaning": comp_before,
        "lineage": bin_lineage(calls, params),
    }
    return result


def _dominant_clades(calls, params) -> set:
    nuclear = [k for k in calls if k.category in NUCLEAR_KEEP and k.vote is not None
               and k.vote.n_loci >= params.min_loci_for_call]
    assigned = sum(k.contig.length for k in nuclear)
    if not assigned:
        return set()
    tally: dict[str, int] = {}
    for k in nuclear:
        for c in k.vote.lineage.clades:
            tally[c] = tally.get(c, 0) + k.contig.length
    return {c for c, v in tally.items() if v / assigned > 0.5}


def _clade_identity(calls, clades, params):
    pids = []
    for k in calls:
        if k.category in NUCLEAR_KEEP and k.vote is not None:
            pids.extend(l.pident for l in k.vote.loci if l.lineage.has_clade(clades))
    if not pids:
        return None
    pids.sort()
    return pids[len(pids) // 2]


def _lineage_is_algal(calls, params) -> bool:
    clades = _dominant_clades(calls, params)
    return any(c in clades for c in params.algal_clades)


BIN_LINEAGE_RANKS = RANKS[:4]       # domain .. class, as organelles.PAIR_MAX_RANK expects


def bin_lineage(calls, params: Params) -> str:
    """The bin's lineage, domain to class, from its retained nuclear contigs.

    A CAT-style walk weighted by assigned bp: at each rank the contigs still
    in agreement with the names chosen above vote, and a name is kept only
    when it holds more than half of that vote. A contig that has no name at a
    rank but does have one deeper (a diatom at "kingdom": Stramenopiles carry
    no kingdom rank in NCBI) votes for "this lineage has no such rank". When
    that vote wins, the rank is skipped instead of ending the walk, and the
    contigs that did name the rank drop out, so a few green contigs cannot
    hang k__Viridiplantae on a diatom. Contigs named neither here nor deeper
    are neutral. The walk ends at the first rank with no majority, or where
    no contig in agreement is named at or below it."""
    active = [k for k in calls if k.category in NUCLEAR_KEEP and k.vote is not None
              and k.vote.n_loci >= params.min_loci_for_call]
    n = len(BIN_LINEAGE_RANKS)
    parts = []
    for i, rank in enumerate(BIN_LINEAGE_RANKS):
        tally: dict[str, int] = {}
        skip_bp = 0
        for k in active:
            name = k.vote.lineage.ranks[i]
            if name:
                tally[name] = tally.get(name, 0) + k.contig.length
            elif any(k.vote.lineage.ranks[i + 1:n]):
                skip_bp += k.contig.length
        voting = sum(tally.values()) + skip_bp
        if not voting:
            break
        dominant = max(sorted(tally), key=tally.get) if tally else None
        if dominant is not None and tally[dominant] * 2 > voting:
            parts.append(f"{rank[0]}__{dominant}")
            active = [k for k in active if k.vote.lineage.ranks[i] in (None, dominant)]
        elif skip_bp * 2 > voting:
            active = [k for k in active if not k.vote.lineage.ranks[i]]
        else:
            break
    return ";".join(parts)
