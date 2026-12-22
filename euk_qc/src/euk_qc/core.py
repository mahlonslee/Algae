"""The check itself: contig classes, decontamination, completeness, chimera,
host veto, algal identity and tier, for one bin."""

from __future__ import annotations

import re
import statistics

from dataclasses import dataclass, field

from .keptlists import bare_busco_id, load_kept_lists, pick_kept_list
from .params import MITO_PROK_CLADES, PLASTID_PROK_CLADES, UNIVERSAL_MARKER_SETS, Params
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


def _prokaryote_lean(v, params: Params) -> str | None:
    """Why a contig whose votes name no domain is still prokaryotic, or None.

    The CAT rule needs one domain to hold over half the vote weight. A bacterial contig whose
    genes hit bacteria on some loci and a bacterial contaminant of a eukaryote reference set
    on others (EukProt's Dinobryon pediforme, for one) has no such domain, and was kept as
    "unknown" with the alga. Here such a contig goes when its eukaryote-only loci are the
    minority and bacterial or mixed loci the majority."""
    if v is None or v.n_loci < params.min_loci_for_call:
        return None
    if v.lineage.at("domain") == "Eukaryota":
        return None
    share = v.domain_support()
    rest = share["prokaryote"] + share["mixed"]
    if share["eukaryote"] < params.contig_min_eukaryote_share and rest > 0.5:
        return (f"votes lean prokaryote: {share['prokaryote']:.0%} of locus weight bacterial, "
                f"{share['mixed']:.0%} mixed, {share['eukaryote']:.0%} eukaryote")
    return None


def domain_screen(calls, params: Params) -> dict:
    """Is the bin as a whole prokaryotic? Two independent counts over the input contigs
    of min_contig_len or more, before cleaning: the domain kinds of every DIAMOND locus
    (weighted by bitscore), and Tiara's calls (weighted by bp) when Tiara was given."""
    w = {"eukaryote": 0.0, "prokaryote": 0.0, "mixed": 0.0, "other": 0.0}
    prok_domains: dict[str, float] = {}
    tiara_bp = {"prokaryote": 0, "classified": 0}
    for k in calls:
        if k.contig.length < params.min_contig_len:
            continue
        if k.vote is not None:
            for l in k.vote.loci:
                d = l.lineage.at("domain")
                kind = ("eukaryote" if d == "Eukaryota" else "prokaryote" if d in ("Bacteria", "Archaea")
                        else "mixed" if d is None else "other")
                w[kind] += l.weight
                if kind == "prokaryote":
                    prok_domains[d] = prok_domains.get(d, 0.0) + l.weight
        if k.tiara is not None and k.tiara.first not in ("", "unknown"):
            tiara_bp["classified"] += k.contig.length
            if k.tiara.first in ("bacteria", "archaea", "prokarya"):
                tiara_bp["prokaryote"] += k.contig.length
    domain_w = w["eukaryote"] + w["prokaryote"] + w["mixed"]
    out = {
        "eukaryote_locus_share": round(w["eukaryote"] / domain_w, 4) if domain_w else None,
        "prokaryote_locus_share": round(w["prokaryote"] / domain_w, 4) if domain_w else None,
        "mixed_locus_share": round(w["mixed"] / domain_w, 4) if domain_w else None,
        "tiara_prokaryote_fraction": (round(tiara_bp["prokaryote"] / tiara_bp["classified"], 4)
                                      if tiara_bp["classified"] else None),
        "prokaryote_domain": max(sorted(prok_domains), key=prok_domains.get) if prok_domains else "Bacteria",
        "reasons": [],
    }
    e = out["eukaryote_locus_share"]
    if e is not None and e < params.min_eukaryote_locus_share:
        out["reasons"].append(
            f"prokaryote bin by DIAMOND votes: {e:.0%} of locus weight is eukaryote-only "
            f"({out['prokaryote_locus_share']:.0%} bacterial/archaeal, {out['mixed_locus_share']:.0%} mixed), "
            f"under {params.min_eukaryote_locus_share:.0%}")
    t = out["tiara_prokaryote_fraction"]
    if t is not None and t > params.max_tiara_prokaryote_fraction:
        out["reasons"].append(f"prokaryote bin by Tiara: {t:.0%} of classified bp is prokaryotic")
    return out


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
    lean = _prokaryote_lean(v, params)
    if lean and t1 != "eukarya":
        return "prokaryote", lean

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
    haplotig = cross = redundant = 0
    surplus: dict = {}          # duplicated markers still counted after the two rules above
    cross_markers: set = set()
    for m in dup_markers:
        if params.collapse_identical_copies and _one_locus(complete[m], by_id, params):
            redundant += 1
            continue
        contigs = {cid for cid, _, _ in complete[m]}
        depths = [by_id[cid].depth for cid in contigs]
        is_haplotig = bool(nuclear_depth and all(d is not None for d in depths)
                           and all(d <= params.haplotig_depth_max * nuclear_depth for d in depths))
        if is_haplotig:
            haplotig += 1
        names = {by_id[cid].vote.lineage.at(chimera_rank) for cid in contigs
                 if by_id[cid].vote is not None and by_id[cid].vote.lineage.at(chimera_rank)}
        if len(names) > 1:
            cross += 1
            cross_markers.add(m)
        if not (is_haplotig and params.ploidy_aware):
            surplus[m] = complete[m]
    dup = len(dup_markers)
    frag = len(fragmented - set(complete))
    eff_dup = dup - redundant - (haplotig if params.ploidy_aware else 0)
    # label only: a close pair of species (94% ANI on the mock) passes this check as
    # readily as real ploidy, so it never changes effective duplication or the tier
    ploidy = ploidy_check(surplus, by_id, cross_markers, params)
    ploidy_like = 0
    if ploidy["status"] == "pass":
        # markers whose copies sit on contigs of different taxa are not ploidy-like
        ploidy_like = sum(1 for m in surplus if m not in cross_markers)
    pct = lambda x: round(100.0 * x / n, 2) if n else 0.0
    comp = pct(single + dup)
    tier_dup = pct(dup) if params.tier_duplication == "raw" else pct(eff_dup)
    return {
        "markers_total": n,
        "single": single,
        "duplicated": dup,
        "fragmented": frag,
        "missing": n - single - dup - frag,
        "completeness": comp,
        "duplication": pct(dup),
        "duplication_identical_copies": pct(redundant),
        "duplication_haplotig_like": pct(haplotig),
        "duplication_cross_taxon": pct(cross),
        "duplication_effective": pct(eff_dup),
        "duplication_ploidy_like": pct(ploidy_like),
        "ploidy_check": ploidy,
        "fragmented_pct": pct(frag),
        "duplication_tier": tier_dup,               # the one the tier uses (params.tier_duplication)
        "strict_score": round(comp - 5 * tier_dup, 2),
        "hits_total": len(table.hits),
        "hits_on_bin": on_bin,
        "lineage_set": table.lineage,
    }


_KMER = 21
_MIN_COPY_BP = 100
_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def _copy_seq(contig: Contig, start, end) -> str:
    lo, hi = sorted((int(start), int(end)))
    return contig.seq[max(lo - 1, 0):hi].upper()


def _kmers(seq: str) -> set:
    return {seq[i:i + _KMER] for i in range(len(seq) - _KMER + 1)}


def _same_sequence(a: str, b: str, share: float) -> bool:
    if len(a) > len(b):
        a, b = b, a
    ka = _kmers(a)
    if not ka:
        return False
    kb = _kmers(b) | _kmers(b.translate(_COMPLEMENT)[::-1])
    return len(ka & kb) >= share * len(ka)


def _kmer_share(a: str, b: str) -> float:
    """Share of the shorter sequence's 21-mers found in the longer one, either strand."""
    if len(a) > len(b):
        a, b = b, a
    ka = _kmers(a)
    if not ka:
        return 0.0
    kb = _kmers(b) | _kmers(b.translate(_COMPLEMENT)[::-1])
    return len(ka & kb) / len(ka)


def _gc(seq: str) -> float | None:
    s = seq.upper()
    gc = s.count("G") + s.count("C")
    at = s.count("A") + s.count("T")
    return 100.0 * gc / (gc + at) if gc + at else None


def ploidy_check(surplus, by_id, cross_markers, params: Params) -> dict:
    """Judge whether a bin's remaining duplicated markers look like ploidy.

    surplus: marker -> copies {(contig, start, end)} still counted as duplicated.
    Passes when, over the markers as a group, the copies are allele-like (median
    21-mer share), sit at the same depth, on contigs of the same GC, and Tiara
    calls those contigs eukaryote. A second organism fails on sequence (another
    species shares almost no 21-mers), and usually on depth or GC as well."""
    out = {"status": "not_run", "markers": len(surplus), "reasons": []}
    if not params.ploidy_check:
        out["reasons"].append("off")
        return out
    if len(surplus) < params.ploidy_min_markers:
        out["reasons"].append(f"{len(surplus)} duplicated markers, fewer than {params.ploidy_min_markers}")
        return out
    shares, gaps, ratios = [], [], []
    tiara_n = tiara_euk = 0
    seen_tiara = set()
    for m, copies in surplus.items():
        seqs, cids = [], []
        for cid, start, end in sorted(copies, key=lambda c: (c[0], -1 if c[1] is None else c[1], -1 if c[2] is None else c[2])):
            call = by_id.get(cid)
            if call is None:
                continue
            cids.append(cid)
            if start is not None and end is not None:
                s = _copy_seq(call.contig, start, end)
                if len(s) >= _MIN_COPY_BP:
                    seqs.append(s)
        if len(seqs) >= 2:
            shares.append(min(_kmer_share(seqs[0], s) for s in seqs[1:]))
        ucids = sorted(set(cids))
        gcs = [g for g in (_gc(by_id[c].contig.seq) for c in ucids if by_id[c].contig.seq) if g is not None]
        if len(gcs) >= 2:
            gaps.append(max(gcs) - min(gcs))
        elif len(ucids) == 1:
            gaps.append(0.0)
        ds = [by_id[c].depth for c in ucids]
        if ds and all(d is not None and d > 0 for d in ds):
            ratios.append(max(ds) / min(ds))
        for c in ucids:
            t = by_id[c].tiara
            if t is not None and c not in seen_tiara:
                seen_tiara.add(c)
                tiara_n += 1
                tiara_euk += t.first == "eukarya"
    med = lambda v: round(sorted(v)[len(v) // 2], 3) if v else None
    out.update({"median_kmer_share": med(shares), "markers_with_sequence": len(shares),
                "median_gc_gap": med(gaps), "markers_with_depth": len(ratios),
                "depth_consistent": round(sum(r <= params.ploidy_max_depth_ratio for r in ratios) / len(ratios), 3)
                if ratios else None,
                "tiara_contigs": tiara_n,
                "tiara_eukarya": round(tiara_euk / tiara_n, 3) if tiara_n else None,
                "cross_taxon_markers": len(cross_markers)})
    fail = out["reasons"]
    if len(shares) < params.ploidy_min_markers:
        fail.append("copy sequences unavailable")
    elif out["median_kmer_share"] < params.ploidy_min_median_kmer_share:
        fail.append(f"copies differ like two species (median 21-mer share {out['median_kmer_share']})")
    if out["median_gc_gap"] is None or out["median_gc_gap"] > params.ploidy_max_median_gc_gap:
        fail.append(f"copy contigs differ in GC (median gap {out['median_gc_gap']} points)")
    if not ratios:
        if params.ploidy_requires_depth:
            fail.append("no contig depths")
    elif out["depth_consistent"] < params.ploidy_min_depth_consistent:
        fail.append(f"copies at different depths (only {out['depth_consistent']:.0%} within "
                    f"{params.ploidy_max_depth_ratio}x)")
    if tiara_n:
        if out["tiara_eukarya"] < params.ploidy_min_tiara_eukarya:
            fail.append(f"Tiara calls only {out['tiara_eukarya']:.0%} of copy contigs eukaryote")
    elif params.ploidy_requires_tiara:
        fail.append("no Tiara calls")
    out["status"] = "fail" if fail else "pass"
    return out


def _one_locus(copies, by_id, params: Params) -> bool:
    """True when every copy of a duplicated marker is the same stretch of DNA.

    The assembler can write one locus into two contigs: a short contig
    contained in a longer one, or two contigs whose ends overlap through a
    shared unitig. BUSCO-style scans then call the gene Duplicated, though the
    genome holds it once. purge_dups removes such copies by self-alignment;
    here only the count is corrected. Copies from a paralog or from another
    organism differ, so they are left as duplicates. Needs the contig
    sequences; without them nothing is collapsed."""
    seqs = []
    for cid, start, end in sorted(copies, key=lambda c: (c[0], -1 if c[1] is None else c[1], -1 if c[2] is None else c[2])):
        call = by_id.get(cid)
        if call is None or start is None or end is None:
            return False
        s = _copy_seq(call.contig, start, end)
        if len(s) < _MIN_COPY_BP:
            return False
        seqs.append(s)
    first = seqs[0]
    return all(_same_sequence(first, s, params.identical_copy_kmer_share) for s in seqs[1:])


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
    # Flags (never change status). 1) reference gap: the bp-weighted median of each voted
    # contig's median best-hit identity. 2) missing rank: voted contigs with a name deeper
    # down but none at a checked rank are invisible to that rank's tally above.
    flags = []
    pid_rows = []
    for k in nuclear:
        if k.vote is None or k.vote.n_loci < params.min_loci_for_call:
            continue
        pids = [l.pident for l in k.vote.loci if l.pident is not None]
        if pids:
            pid_rows.append((statistics.median(pids), k.contig.length))
    median_pid = _weighted_median(pid_rows)
    ref_gap = {"median_best_hit_pident": None if median_pid is None else round(median_pid, 1),
               "threshold": params.reference_gap_pident}
    if median_pid is not None and median_pid < params.reference_gap_pident:
        ref_gap["flag"] = True
        flags.append(f"reference_gap: median best-hit identity {median_pid:.0f}% (under "
                     f"{params.reference_gap_pident:.0f}%); the chimera verdict is less reliable for a "
                     f"poorly referenced lineage. Verdict unchanged")
    missing = {}
    own_class = per_rank.get("class", {}).get("dominant")
    if params.missing_rank_flag:
        for rank in params.chimera_ranks:
            i = RANKS.index(rank)
            unnamed_bp = assigned_bp = own_bp = 0
            for k in nuclear:
                if k.vote is None or k.vote.n_loci < params.min_loci_for_call:
                    continue
                lin = k.vote.lineage
                if lin.at(rank):
                    assigned_bp += k.contig.length
                elif own_class and lin.at("class") == own_class:
                    own_bp += k.contig.length
                    continue        # the bin's own lineage has no name at this rank (red algae, diatoms)
                elif any(lin.ranks[j] for j in range(i + 1, len(RANKS))):
                    unnamed_bp += k.contig.length
            if unnamed_bp:
                share = unnamed_bp / ((assigned_bp + unnamed_bp) or 1)
                # at least half the voted bp unranked here: the bin's own lineage most likely has
                # no name at this rank (diatoms and ciliates have no kingdom), so report, don't flag
                own_unranked = unnamed_bp + own_bp >= assigned_bp
                missing[rank] = {"bp": unnamed_bp, "share": round(share, 4), "own_lineage_unranked": own_unranked}
                if (not own_unranked and unnamed_bp >= params.min_foreign_bp
                        and share > params.max_foreign_fraction):
                    flags.append(f"missing_rank: {share:.1%} of assigned bp has no {rank} name in the "
                                 f"taxonomy and is not counted at {rank}; it may be foreign (e.g. "
                                 f"stramenopiles). Verdict unchanged")
    top_rank = params.chimera_ranks[-1] if params.chimera_ranks else "phylum"
    if per_rank.get(top_rank, {}).get("assigned_fraction", 0.0) < params.min_assigned_fraction and status == "pass":
        status = "not_assessable"
        reasons.append(f"under {params.min_assigned_fraction:.0%} of bp assigned at {top_rank}")
    return {"status": status, "reasons": reasons, "ranks": per_rank,
            "reference_gap": ref_gap, "missing_rank": missing, "flags": flags}


def _weighted_median(rows):
    """rows: (value, weight). The value at half the total weight."""
    rows = sorted(r for r in rows if r[1] > 0)
    total = sum(w for _, w in rows)
    if not total:
        return None
    acc = 0
    for v, w in rows:
        acc += w
        if acc >= total / 2:
            return v
    return rows[-1][0]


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

NO_RRNA_REASON_ANY = "HQ markers, but no nuclear 18S/28S found in the bin"
NO_RRNA_PREFIX = "HQ markers, but nuclear rRNA missing: "


def evaluate_bin(name, contigs, *, tiara=None, votes=None, depths=None, circular_ids=None,
                 markers: MarkerTable | None = None, marker_subset=None, rrna=None,
                 host_screen=None, rrna_linked=None, params: Params | None = None,
                 reference_markers: MarkerTable | None = None, eukcc: dict | None = None) -> BinResult:
    """rrna: contig -> rRNA types found on it (barrnap or scan-rrna). rrna_linked: the
    rDNA components link-rrna tied to this bin from outside it (rows of rrna_links.tsv).
    reference_markers: a second marker table (eukaryota_odb12) scored the same way after
    cleaning, for comparison with other catalogues; it never sets the tier. eukcc: the bin's
    EukCC row (readers.read_eukcc), reported as given; EukCC runs on the uncleaned bin."""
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
    rel = relative_completeness(markers, calls, nuclear_depth, marker_subset, params)
    comp_ref = (completeness(reference_markers, calls, nuclear_depth, NUCLEAR_KEEP, params)
                if reference_markers is not None else {})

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
    set_check = marker_set_fit(comp.get("lineage_set", ""), _dominant_clades(calls, params), params)
    if set_check:
        flags.append(set_check)
    if chim["status"] == "warn":
        flags.append("chimera warning: " + "; ".join(chim["reasons"]))
    flags.extend(chim.get("flags", []))
    if rel.get("flag"):
        flags.append(rel["flag"])
    if eukcc and eukcc.get("bad_quality"):
        flags.append("eukcc_bad_quality: EukCC's marker set is supported by under half of the alignments")
    red = comp.get("duplication_identical_copies") or 0.0
    if params.redundant_copies_flag and red >= params.redundant_copies_flag:
        effect = ("counted in the raw duplication that sets the tier" if params.tier_duplication == "raw"
                  else "grade unchanged (tier on effective duplication)")
        flags.append(f"redundant_copies: {red}% of markers have identical copies on two contigs, so much of "
                     f"the genome was written twice and bp and contig count are inflated; {effect}. "
                     f"Remove the redundant contigs before release (dedup_bin.py)")
    pc = comp.get("ploidy_check") or {}
    if comp.get("duplication_ploidy_like"):
        flags.append(f"possible_ploidy: {comp['duplication_ploidy_like']}% of markers duplicated with "
                     f"allele-like copies (median 21-mer share {pc.get('median_kmer_share')}, "
                     f"GC gap {pc.get('median_gc_gap')}, {pc.get('depth_consistent')} at equal depth"
                     + (f", Tiara eukaryote {pc.get('tiara_eukarya')}" if pc.get('tiara_contigs') else ", no Tiara calls")
                     + f"). Label only, grade unchanged: a merge of two close species looks the "
                     f"same, so review before trusting this bin as one genome")
    elif pc.get("status") == "fail" and (comp.get("duplication_effective") or 0) > params.mq_duplication:
        flags.append("ploidy_check_failed: " + "; ".join(pc.get("reasons", [])))

    plastid_bp, mito_bp = bp(("plastid",)), bp(("mitochondrion",))
    lineage_algal = _lineage_is_algal(calls, params)
    nuclear_ids = {k.contig.id for k in calls if k.category in NUCLEAR_KEEP}
    rrna_nuclear = sorted({t for cid in nuclear_ids for t in rrna.get(cid, ()) if t in ("18S", "28S", "5.8S")})
    rrna_linked = list(rrna_linked or [])
    linked_types = sorted({t for row in rrna_linked for t in str(row.get("rrna_types", "")).split(",")
                           if t in ("18S", "28S", "5.8S")})
    # rule "any": a nuclear 18S or 28S (as in Xu's bm-qc); a 5.8S alone is listed but not enough.
    # rule "all": every type in hq_rrna_types (the GSC MIMAG checklist's eukaryote HQ draft).
    found_rrna = set(rrna_nuclear) | (set(linked_types) if params.hq_accepts_linked_rrna else set())
    missing_rrna = []
    if params.hq_requires_rrna:
        if params.hq_rrna_rule == "all":
            missing_rrna = [t for t in params.hq_rrna_types if t not in found_rrna]
        elif not found_rrna & {"18S", "28S"}:
            missing_rrna = ["18S", "28S"]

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

    screen = domain_screen(calls, params)
    reasons = []
    if veto:
        reasons.append("host veto: " + veto)
    if labelled == 0 or (euk_bp + prok_bp) == 0:
        reasons.append("no eukaryote or prokaryote labels: eukaryote status unconfirmed")
    elif euk_fraction < params.min_eukaryote_fraction:
        reasons.append(f"only {euk_fraction:.0%} of labelled bp is eukaryotic: not a eukaryote bin")
    reasons.extend(screen["reasons"])
    # a bin that is not a eukaryote carries no eukaryote lineage: its few eukaryote-voting
    # contigs named classes such as Chrysophyceae on bacterial bins
    prokaryote_bin = bool(screen["reasons"]) or (
        (euk_bp + prok_bp) > 0 and euk_fraction < params.min_eukaryote_fraction)
    if prokaryote_bin:
        alga = "not_algal"      # the value pilot_runner reads; the reasons say why
    if chim["status"] == "fail":
        reasons.append("chimera: " + "; ".join(chim["reasons"]))

    c = comp.get("completeness")
    d = comp.get("duplication_tier")
    tier_basis = "raw"
    no_set = lineage_without_set(comp.get("lineage_set", ""), _dominant_clades(calls, params), params)
    if (c is not None and no_set and params.tier_on_reference_without_set
            and comp_ref.get("completeness") is not None):
        c, d = comp_ref["completeness"], comp_ref.get("duplication_tier", comp_ref.get("duplication"))
        tier_basis = "reference"
        flags.append(f"tier_on_reference_set: {no_set} has no BUSCO set of its own, so the tier uses the "
                     f"eukaryota table ({c}% complete, {d}% duplicated) instead of "
                     f"{comp.get('lineage_set')} ({comp.get('completeness')}%)")
    elif c is not None and rel.get("calibrated") and params.relative_tiering:
        c = rel["completeness"]
        tier_basis = "relative"
        flags.append(f"tier_on_relative_completeness: {c}% of the {rel['markers_total']} genes that all "
                     f"{rel['refs']} {rel['clade']} reference genomes carry ({rel['list']}); "
                     f"raw {comp.get('completeness')}% on the whole set")
    if reasons:
        tier = "rejected"
    elif c is None:
        tier = "unscored"
        reasons.append("no marker table")
    elif c >= params.hq_completeness and d < params.hq_duplication and not missing_rrna:
        tier = "HQ"
    elif c >= params.mq_completeness and d <= params.mq_duplication:
        tier = "MQ"
        if c >= params.hq_completeness and d < params.hq_duplication:
            if params.hq_rrna_rule == "all":
                reasons.append(NO_RRNA_PREFIX + ", ".join(missing_rrna))
            else:
                reasons.append(NO_RRNA_REASON_ANY
                               + (" or linked to it" if params.hq_accepts_linked_rrna else ""))
    else:
        tier = "LQ"
        reasons.append(f"completeness {c}%{f' ({tier_basis})' if tier_basis != 'raw' else ''} "
                       f"/ {params.tier_duplication} duplication {d}% below MQ")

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
        "nuclear_rrna_linked": linked_types,
        "rrna_links": rrna_linked,
        "hq_markers": c is not None and c >= params.hq_completeness and d < params.hq_duplication,
        "missing_rrna": missing_rrna,
        "hq_rrna_rule": params.hq_rrna_rule if params.hq_requires_rrna else "off",
        "tier_duplication_basis": params.tier_duplication,
        "reference_markers": comp_ref,
        "eukcc": dict(eukcc or {}),
        "host_veto": veto,
        "flags": flags,
        "chimera": chim,
        "markers": comp,
        "markers_before_cleaning": comp_before,
        "lineage": (f"d__{screen['prokaryote_domain']}" if prokaryote_bin else bin_lineage(calls, params)),
        "eukaryote_locus_share": screen["eukaryote_locus_share"],
        "prokaryote_locus_share": screen["prokaryote_locus_share"],
        "mixed_locus_share": screen["mixed_locus_share"],
        "tiara_prokaryote_fraction": screen["tiara_prokaryote_fraction"],
        "marker_set": comp.get("lineage_set", ""),
        "relative": rel,
        "relative_completeness": rel.get("completeness"),
        "relative_list": rel.get("list", ""),
        "relative_refs": rel.get("refs"),
        "tier_basis": tier_basis if tier in ("HQ", "MQ", "LQ") else "",
    }
    return result


def relative_completeness(table: MarkerTable | None, calls, nuclear_depth, subset, params: Params) -> dict:
    """Completeness on the bin's lineage kept list (keptlists.py), or {} when none fits.

    {"completeness", "markers_total", "list", "clade", "refs", "calibrated", "flag"}. calibrated:
    the list was made from at least relative_min_refs reference genomes and leaves at least
    relative_min_markers of the table's markers, so the tier may be set on it."""
    if not params.relative_completeness or table is None or not table.markers:
        return {}
    clades = _dominant_clades(calls, params)
    watched = next((c for c in params.ceiling_watch_clades if c in clades), None)
    kept, calibrated = pick_kept_list(load_kept_lists(params.kept_lists_dir), table.lineage,
                                      clades, params.relative_min_refs, table.grader)
    if kept is None:
        other = sorted({k.grader for k in load_kept_lists(params.kept_lists_dir)
                        if k.marker_set == (table.lineage or "").lower() and k.clade in clades})
        if other:
            return {"flag": f"relative_completeness_uncalibrated: kept lists for this lineage on "
                            f"{table.lineage} exist only for {', '.join(other)} tables, and this table "
                            f"was made by {table.grader or 'an unnamed tool'}; graders find different "
                            "genes, so none is used"}
        if watched and table.lineage:
            return {"flag": f"lineage_ceiling_unknown: no kept list for this {watched} lineage on "
                            f"{table.lineage}; finished genomes of some {watched} lineages score well "
                            "under 100% on their own set, so completeness may read low"}
        return {}
    # compleasm writes "1000at2763", scan-markers writes "1000". pick_kept_list already matched the
    # set exactly, so the number alone names the same gene.
    markers = {m for m in table.markers if bare_busco_id(m) in kept.markers}
    if subset is not None:
        markers &= subset
    r = completeness(table, calls, nuclear_depth, NUCLEAR_KEEP, params, markers)
    n = r.get("markers_total", 0)
    out = {"completeness": r.get("completeness") if n else None, "markers_total": n,
           "list": kept.name, "clade": kept.clade, "refs": len(kept.refs), "calibrated": False}
    if n < params.relative_min_markers:
        out["flag"] = (f"relative_completeness_uncalibrated: kept list {kept.name} leaves only {n} of "
                       f"the table's markers (needs {params.relative_min_markers})")
    elif not calibrated:
        out["flag"] = (f"relative_completeness_uncalibrated: kept list {kept.name} comes from "
                       f"{len(kept.refs)} reference genome(s) (needs {params.relative_min_refs}); "
                       "reported, not used for the tier")
    else:
        out["calibrated"] = True
    return out


def set_stem(name: str) -> str:
    """rhodophyta_odb12.2, rhodophyta_odb12 or rhodophyta -> rhodophyta."""
    return re.split(r"_odb\d", name.strip().lower(), maxsplit=1)[0]


def marker_set_fit(lineage_set: str, clades, params: Params) -> str | None:
    """A flag when the BUSCO set a bin was graded on does not fit the bin's lineage, else None.

    The first clade of params.clade_marker_sets (in its order) among the bin's dominant clades
    decides which sets fit. Nothing is said when the table does not name its set, when no
    clade with a set of its own dominates, or when the set is eukaryota (it fits every bin)."""
    if not lineage_set:
        return None
    used = set_stem(lineage_set)
    if used in UNIVERSAL_MARKER_SETS:
        return None
    clade = next((c for c in params.clade_marker_sets if c in clades), None)
    if clade is None:
        return None
    fits = [set_stem(s) for s in params.clade_marker_sets[clade]]
    if used in fits:
        return None
    if set(fits) <= set(UNIVERSAL_MARKER_SETS):
        return (f"marker_set_mismatch: the bin is {clade}, which has no BUSCO set of its own, but was graded "
                f"on {lineage_set}, a set for another group, so completeness reads low; a eukaryota_odb12 "
                f"table (reference markers) grades it")
    return (f"marker_set_mismatch: the bin is {clade} but was graded on {lineage_set}, so completeness "
            f"reads low; grade it with {fits[0]}_odb12 (add that set to euk_qc scan-markers --lineage)")


def lineage_without_set(lineage_set: str, clades, params: Params) -> str | None:
    """The bin's clade when the first clade of params.clade_marker_sets among its dominant clades
    has only universal sets (eukaryota) and the bin was graded on another set; else None."""
    if not lineage_set or set_stem(lineage_set) in UNIVERSAL_MARKER_SETS:
        return None
    clade = next((c for c in params.clade_marker_sets if c in clades), None)
    if clade is None:
        return None
    fits = {set_stem(s) for s in params.clade_marker_sets[clade]}
    return clade if fits and fits <= set(UNIVERSAL_MARKER_SETS) else None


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
            # keep the contigs that name it and the neutral ones. A contig named deeper but
            # not here belongs to a lineage without this rank, so it drops out too: it must
            # not go on to name the ranks below (k__Viridiplantae;p__Bacillariophyta)
            active = [k for k in active if k.vote.lineage.ranks[i] == dominant
                      or not any(k.vote.lineage.ranks[i:n])]
        elif skip_bp * 2 > voting:
            active = [k for k in active if not k.vote.lineage.ranks[i]]
        else:
            break
    return ";".join(parts)
