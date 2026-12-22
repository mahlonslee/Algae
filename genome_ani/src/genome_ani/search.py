"""Windowed k-mer ANI of a bin against the reference database.

For each bin:

1. Every contig is cut into windows of `window` bp (10 kb by default; a contig
   shorter than 1.5 windows is one window). Each window's k-mers are sampled at
   the database's scale.
2. Screen: the bin's values thinned to the index scale are looked up in the index,
   and the `candidates` genomes sharing the most (at least `min_screen_hits`) are
   kept.
3. For each candidate, each window's containment c (share of its sampled k-mers
   found in the genome) is counted. A window is *aligned* when at least
   `min_window_hits` of its k-mers are found; with 50 sampled k-mers per 10 kb
   window that happens for windows at about 87% identity or more, and almost never
   by chance.
4. Aligned fraction (AF) = aligned window bp / assessed window bp. Windows with
   fewer than 10 sampled k-mers (mostly contigs under about 2 kb) are not assessed.
   When the assessed windows cover less than `min_assessed_pct` (50%) of the bin,
   the AF of the rest is unknown, so the bin is `not_assessed` (flag
   `low_assessed_fraction`) whatever its hits; ani.tsv's `assessed_pct` shows how
   much was assessed. Each aligned
   window's identity is c ** (1/k), the standard conversion from k-mer containment
   to identity (Mash, sourmash, skani's own screen), and ANI is their mean weighted
   by window length, as fastANI and skani average over fragments. (Pooling the
   containment first would let the most similar windows dominate, because
   containment falls as identity to the 21st power.)

Like skani, this reports ANI over the shared part and the aligned fraction
separately, so a fragmentary bin that is 99% identical to a reference over 40% of
its length reads as ANI 99, AF 40, not as a low ANI. Unlike skani it does not
align, so ANI below about 90% is a rough estimate, and an alignment-based tool
should confirm any call close to the cut-off. A bin is a known species when its
ANI to some reference is at least `min_ani` (95) with an AF of at least `min_af`
(25%), Xu's rule.

Pure standard library.
"""

from __future__ import annotations

import math
import multiprocessing as mp
import sys
from dataclasses import dataclass, field
from pathlib import Path

from bisect import bisect_left

from .catalog import genus_of
from .db import Database, Genome
from .kmers import hash_sequence, read_fasta, threshold

DEFAULT_WINDOW = 10_000
DEFAULT_MIN_ANI = 95.0
DEFAULT_MIN_AF = 25.0
DEFAULT_CANDIDATES = 10
DEFAULT_MIN_SCREEN_HITS = 3
DEFAULT_MIN_WINDOW_HITS = 3
MIN_WINDOW_KMERS = 10       # windows with fewer sampled k-mers are not assessed
NEAR_BELOW, NEAR_ABOVE = 1.0, 1.5   # ani_near_cutoff band around min_ani
MIN_BIN_KMERS = 100         # bins with fewer assessed k-mers are not assessed
DEFAULT_MIN_ASSESSED_PCT = 50.0   # bins with less of their bp in assessed windows are not assessed

CALLS = ("known_species", "new_species", "no_close_genome", "not_assessed")
HIT_COLUMNS = ["bin", "rank", "ref", "organism", "group", "ani", "af_query", "af_ref",
               "aligned_windows", "assessed_windows", "shared_kmers", "screen_hits", "ref_bp",
               "ncbi_flag"]              # appended: NCBI marks this reference atypical (why)
BIN_COLUMNS = ["bin", "bp", "windows", "assessed_windows", "assessed_bp", "assessed_pct", "sampled_kmers",
               "call", "ani", "af_query", "af_ref", "best_ref", "best_organism", "best_group",
               "second_ref", "second_ani", "second_af_query", "references_hit", "flags",
               "best_ref_ncbi_flag",     # appended: NCBI marks the best reference atypical (why)
               "genus_not_compared",     # appended: assemblies of the genera hit that are not in the database
               "second_closer_pct", "mix_with"]   # appended: two_species_mix
UNCHECKED_GENUS = "unchecked_assemblies_in_genus"


@dataclass
class Window:
    contig: str
    start: int
    end: int
    values: frozenset


@dataclass
class BinSketch:
    name: str
    bp: int
    windows: list[Window]


@dataclass
class Hit:
    gid: int
    screen_hits: int
    ref: Genome | None = None             # the genome itself, so names never depend on a later index
    ani: float | None = None
    af_query: float = 0.0
    af_ref: float = 0.0
    aligned: int = 0
    assessed: int = 0
    shared: int = 0
    idents: dict = field(default_factory=dict, repr=False)   # assessed-window index -> identity


@dataclass
class BinResult:
    name: str
    bp: int
    windows: int
    assessed_windows: int
    assessed_bp: int
    sampled: int
    call: str
    hits: list[Hit] = field(default_factory=list)
    best: Hit | None = None
    flags: list[str] = field(default_factory=list)
    second_closer_pct: float | None = None   # bp share of the bin closer to another species than to best
    mix_with: str = ""                       # that other species

    @property
    def assessed_pct(self) -> float:
        return 100.0 * self.assessed_bp / self.bp if self.bp else 0.0


def bin_name(path: Path) -> str:
    n = path.name
    if n.lower().endswith(".gz"):
        n = n[:-3]
    return n.rsplit(".", 1)[0] if "." in n else n


def window_bounds(n: int, window: int) -> list[tuple[int, int]]:
    """Cut a contig of n bp into windows of about `window` bp; the last window takes
    the remainder, so no window is shorter than half a window unless the contig is."""
    if n <= window * 1.5:
        return [(0, n)]
    parts = max(1, round(n / window))
    step = n / parts
    return [(round(i * step), round((i + 1) * step)) for i in range(parts)]


def sketch_bin(path: str | Path, k: int, scaled: int, window: int = DEFAULT_WINDOW,
               name: str | None = None) -> BinSketch:
    path = Path(path)
    lim = threshold(scaled)
    wins = []
    bp = 0
    for cid, seq in read_fasta(path):
        bp += len(seq)
        for s, e in window_bounds(len(seq), window):
            # windows overlap by k-1 so that every k-mer of the contig is in one window
            vals = frozenset(hash_sequence(seq[s:min(len(seq), e + k - 1)], k, lim))
            wins.append(Window(cid, s, e, vals))
    return BinSketch(name or bin_name(path), bp, wins)


def _sketch_task(task):
    return sketch_bin(*task)


def ani_from_containment(c: float, k: int) -> float:
    return 100.0 * (c ** (1.0 / k)) if c > 0 else 0.0


def compare(b: BinSketch, db: Database, *, candidates: int = DEFAULT_CANDIDATES,
            min_screen_hits: int = DEFAULT_MIN_SCREEN_HITS, min_window_hits: int = DEFAULT_MIN_WINDOW_HITS,
            min_ani: float = DEFAULT_MIN_ANI, min_af: float = DEFAULT_MIN_AF,
            min_assessed_pct: float = DEFAULT_MIN_ASSESSED_PCT) -> BinResult:
    k = db.k
    assessed = [w for w in b.windows if len(w.values) >= MIN_WINDOW_KMERS]
    assessed_bp = sum(w.end - w.start for w in assessed)
    sampled = sum(len(w.values) for w in assessed)
    res = BinResult(b.name, b.bp, len(b.windows), len(assessed), assessed_bp, sampled, "not_assessed")
    if sampled < MIN_BIN_KMERS or assessed_bp == 0:
        res.flags.append("too_few_kmers")
        return res
    lim = db.index_limit
    screen = set()
    for w in assessed:
        screen.update(v for v in w.values if (v >> 32) < lim)
    counts = db.shared_counts(screen)
    cands = sorted((g for g, n in counts.items() if n >= min_screen_hits), key=lambda g: (-counts[g], g))
    for gid in cands[:candidates]:
        ref = db.values_of(gid)
        nref = len(ref)
        h = Hit(gid, counts[gid], ref=db.genomes[gid], assessed=len(assessed))
        ident_bp = 0.0
        aligned_bp = 0
        for wi, w in enumerate(assessed):
            n = 0
            for v in w.values:
                j = bisect_left(ref, v)
                if j < nref and ref[j] == v:
                    n += 1
            h.shared += n
            if n >= min_window_hits:
                h.aligned += 1
                wbp = w.end - w.start
                ident = ani_from_containment(n / len(w.values), k)
                h.idents[wi] = ident
                ident_bp += ident * wbp
                aligned_bp += wbp
        if h.aligned:
            h.ani = ident_bp / aligned_bp
        h.af_query = 100.0 * aligned_bp / assessed_bp
        g = h.ref
        h.af_ref = min(100.0, 100.0 * aligned_bp / g.bp) if g.bp else 0.0
        res.hits.append(h)
    res.hits.sort(key=lambda h: (-(h.af_query >= min_af), -(h.ani or 0), -h.af_query, h.gid))
    res.hits = [h for h in res.hits if h.aligned]
    good = [h for h in res.hits if h.af_query >= min_af]
    if good:
        res.best = good[0]
        res.call = "known_species" if (res.best.ani or 0) >= min_ani else "new_species"
    else:
        res.call = "no_close_genome"
        if res.hits:
            res.best = max(res.hits, key=lambda h: (h.af_query, h.ani or 0))
    if res.call != "known_species" and any((h.ani or 0) >= min_ani for h in res.hits):
        # 95% or more over less than min_af of the bin: a shared fragment (organelle-like
        # contigs, contamination, a chimera) or a fragmentary reference. Worth a look.
        res.flags.append("partial_match_at_species_level")
    if res.best is not None and res.best.ani is not None and \
            min_ani - NEAR_BELOW <= res.best.ani < min_ani + NEAR_ABOVE:
        # k-mer ANI reads high where divergence varies along the genome (conserved genes,
        # fast intergenic DNA): up to about 1 point above skani in tests, so the band
        # above the cut-off is wider than the band below
        res.flags.append("ani_near_cutoff")
    if res.call == "known_species":
        # every reference at the species line counts, not only the runner-up: a second
        # assembly of the best species (a stale sketch, an extend representative) can sit
        # between the best hit and a differently named species that also passes
        best_species = res.best.ref.organism.split()[:2]
        if any(h.ref.organism.split()[:2] != best_species for h in good[1:] if (h.ani or 0) >= min_ani):
            res.flags.append("two_species_at_95")
    mix_signals(res, assessed, min_af)
    if res.best is not None and (res.second_closer_pct or 0) >= MIX_SECOND_PCT:
        res.flags.append(MIX_FLAG)
    if res.assessed_pct < min_assessed_pct:
        # most of the bin is in windows too sparse to assess (short contigs): the AF says
        # nothing about them, so no call either way; the hits are still reported
        res.call = "not_assessed"
        res.flags.append("low_assessed_fraction")
    return res


# Two genomes in one bin (two_species_mix). A bin that merges two sister species (95 to 96% ANI;
# mock v2's Microchloropsis pair, mock v1's Bathycoccus pair) shares single-copy markers between
# them, so marker duplication stays low while 40% of the bin is the other species. The windows
# show it when both species have a genome in the catalog: second_closer_pct is the share of the
# bin's assessed bp whose windows are at least MIX_DELTA points closer to another named species
# among the hits (aligned to at least min_af of the bin) than to the best one. A single genome sits
# between two references evenly: on 23 pilot bins (Micromonas, Ostreococcus, Bathycoccus and
# Microchloropsis, many with a second name at 99%) it read 0 to 4.3%, and on a CCMP1894 bin against
# the CCMP526 and M. salina genomes 6.3%. Simulated M. gaditana + M. salina bins read 15.7% (10% of
# the bin from the sister), 24.4% (20%) and 41.8% (40%). A merge whose sister has no genome in the
# catalog is not seen here: one strain's windows vary too much along the genome to tell a 10 to 20%
# admixture from strain divergence by identity alone.
MIX_FLAG = "two_species_mix"
MIX_DELTA = 1.5
MIX_SECOND_PCT = 12.0
MIX_MIN_WINDOWS = 20


def _species(organism: str) -> tuple:
    return tuple(organism.split()[:2])


def mix_signals(res: BinResult, assessed: list[Window], min_af: float) -> None:
    """Fill res.second_closer_pct and res.mix_with (see MIX_* above)."""
    b = res.best
    if b is None or b.ani is None or len(b.idents) < MIX_MIN_WINDOWS:
        return
    wbp = [w.end - w.start for w in assessed]
    total = sum(wbp)
    best_sp = _species(b.ref.organism)
    others = [h for h in res.hits if h is not b and h.af_query >= min_af and _species(h.ref.organism) != best_sp]
    best_pct = 0.0
    for h in others[:3]:
        closer = sum(wbp[i] for i, v in h.idents.items() if v - b.idents.get(i, 0.0) >= MIX_DELTA)
        pct = 100.0 * closer / total if total else 0.0
        if pct > best_pct:
            best_pct, res.mix_with = pct, h.ref.organism
    res.second_closer_pct = best_pct


def search(db_path: str | Path, fastas: list[Path], *, threads: int = 1, window: int = DEFAULT_WINDOW,
           progress=None, **kw) -> list[BinResult]:
    """Compare each FASTA (one bin each) with the database."""
    fastas = [Path(f) for f in fastas]
    names = [bin_name(f) for f in fastas]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        raise ValueError(f"two inputs with the same bin name: {dup}")
    out = []
    with Database(db_path) as db:
        tasks = [(f, db.k, db.scaled, window) for f in fastas]
        threads = max(1, min(int(threads), len(tasks), 60 if sys.platform == "win32" else 10 ** 6))
        if threads > 1:
            with mp.get_context("spawn").Pool(threads) as pool:
                sketches = pool.imap(_sketch_task, tasks)
                for b in sketches:
                    out.append(compare(b, db, **kw))
                    if progress:
                        progress(b.name)
        else:
            for t in tasks:
                b = _sketch_task(t)
                out.append(compare(b, db, **kw))
                if progress:
                    progress(b.name)
    return out


def _fmt(x: float | None, nd: int = 2) -> str:
    return "" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{nd}f}"


def _not_compared(r: BinResult, left_out: dict) -> str:
    """For a bin that is not a known species: "Genus:n" for each genus among its hits (over at
    least 1% of the bin) with n assemblies at NCBI that the database leaves out. One species
    name can cover several species, so such a bin may belong to one of them."""
    if r.call not in ("new_species", "no_close_genome"):
        return ""
    genera = dict.fromkeys(genus_of(h.ref.organism) for h in r.hits if h.af_query >= 1.0)
    return ";".join(f"{g}:{left_out[g]}" for g in genera if left_out.get(g))


def result_rows(results: list[BinResult], ncbi_flags: dict | None = None,
                left_out: dict | None = None) -> tuple[list[dict], list[dict]]:
    """ncbi_flags: accession -> NCBI's atypical flag (catalog.ncbi_flags), shown beside the
    reference, so a known_species call against a contaminated or atypical assembly is visible.
    left_out: genus -> assemblies not in the database (catalog.genus_left_out); a new_species or
    no_close_genome call in such a genus is flagged unchecked_assemblies_in_genus, because it
    stands only once the bin has been compared with them."""
    nf = ncbi_flags or {}
    bins, hits = [], []
    for r in results:
        b = r.best
        g = b.ref if b else None
        second = next((h for h in r.hits if b is not None and h.gid != b.gid), None)
        g2 = second.ref if second else None
        unchecked = _not_compared(r, left_out or {})
        bins.append({
            "bin": r.name, "bp": r.bp, "windows": r.windows, "assessed_windows": r.assessed_windows,
            "assessed_bp": r.assessed_bp, "assessed_pct": _fmt(r.assessed_pct, 1), "sampled_kmers": r.sampled, "call": r.call,
            "ani": _fmt(b.ani) if b else "", "af_query": _fmt(b.af_query, 1) if b else "",
            "af_ref": _fmt(b.af_ref, 1) if b else "",
            "best_ref": g.id if g else "", "best_organism": g.organism if g else "",
            "best_group": g.group if g else "",
            "second_ref": f"{g2.id} {g2.organism}".strip() if g2 else "",
            "second_ani": _fmt(second.ani) if second else "",
            "second_af_query": _fmt(second.af_query, 1) if second else "",
            "references_hit": len(r.hits), "flags": ",".join(r.flags + ([UNCHECKED_GENUS] if unchecked else [])),
            "best_ref_ncbi_flag": nf.get(g.id, "") if g else "",
            "genus_not_compared": unchecked,
            "second_closer_pct": _fmt(r.second_closer_pct, 1), "mix_with": r.mix_with,
        })
        for i, h in enumerate(r.hits, 1):
            gg = h.ref
            hits.append({"bin": r.name, "rank": i, "ref": gg.id, "organism": gg.organism, "group": gg.group,
                         "ani": _fmt(h.ani), "af_query": _fmt(h.af_query, 1), "af_ref": _fmt(h.af_ref, 1),
                         "aligned_windows": h.aligned, "assessed_windows": h.assessed,
                         "shared_kmers": h.shared, "screen_hits": h.screen_hits, "ref_bp": gg.bp,
                         "ncbi_flag": nf.get(gg.id, "")})
    return bins, hits
