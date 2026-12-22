"""Calibrate the novelty thresholds with leave-one-taxon-out tests.

The novelty call turns "percent identity to the closest reference" into
"known species / new species / new genus ... candidate". The cut-offs are
only trustworthy if they are measured, so this module measures them on the
reference set itself:

1. Pick query sequences from named algal species, spread over the main algal
   lineages (green, red, charophyte, diatoms, other ochrophytes, haptophytes,
   cryptophytes, dinoflagellates, euglenids, chlorarachniophytes,
   glaucophytes), one per species and spread across genera.
2. For each query, hide from the references, in turn: the query record only,
   its whole species, its genus, family, order and class. Each hiding level
   simulates a genome whose closest relative in the references is a
   conspecific, a congener, a confamilial and so on.
3. Find the best identity to what is left, with the same BLAST settings and
   coverage rule the pipeline uses (dc-megablast, one HSP per subject,
   e-value 1e-20, at least 70% of the query covered).
4. The truth for each test is the finest named rank the query still shares
   with any remaining reference. For each rank, the threshold is the identity
   that best separates "a reference sharing this rank remains" from "none
   does", by balanced accuracy with every lineage weighted equally.
5. Genera are split into two halves; thresholds fitted on one half are scored
   on the other, so the reported accuracy is out-of-sample.

One BLAST search per query (with a generous hit list) covers most hiding
levels, because hiding is just dropping hits. Where the hidden taxon is so
large that the hit list held nothing else, the query is searched again
against the database minus that taxon (BLAST's -negative_seqidlist).

Everything here runs on Windows and Linux with BLAST+ only.
"""

from __future__ import annotations

import json
import random
import re
import tempfile
import zlib
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Iterable, Sequence

from .fasta import read_fasta, seq_id, write_fasta
from .refdb import RefSet
from .taxonomy import (
    NOVELTY_BY_DEEPEST_RANK,
    NOVELTY_ORDER,
    RANK_INDEX,
    RANKS,
    SCORED_RANKS,
    Lineage,
    Thresholds,
    algal_group,
    thresholds_to_dict,
)
from .tools import Toolbox, _needs_staging, run, scratch_root

# Hiding levels: None hides only the query record itself.
HIDE_LEVELS: tuple[str | None, ...] = (None, "species", "genus", "family", "order", "class")

# Query length window per marker: near full length, and not so long that the
# record carries introns or flanking sequence (real extracts have introns cut).
QUERY_LENGTH = {"18S": (1600, 2100), "16S_plastid": (1300, 1700), "rbcL": (1200, 1500)}

_SHORT_ID = re.compile(r"(?:^|\|)r(\d+)(?:\||$)")
_PLACEHOLDER = re.compile(r"(_X+(_|$))|(_sp\.)|(^Unknown)")


def is_placeholder(name: str) -> bool:
    """PR2-style unnamed taxa: 'Foo_X', 'Foo_XX', 'Foo_X_sp.', 'Foo_sp.'."""
    return bool(_PLACEHOLDER.search(name))


def prefix_len(a: Lineage, b: Lineage) -> int:
    """Number of leading ranks with equal names (placeholders included)."""
    n = 0
    for x, y in zip(a, b):
        if x != y:
            break
        n += 1
    return n


def named_depth(query: Lineage, d: int) -> bool:
    """True when the query's rank at depth d (1-based) is a real name."""
    return d >= 1 and not is_placeholder(query[d - 1])


def novelty_for_depth(depth: int) -> str:
    """Expected novelty call when the closest reference shares `depth` ranks."""
    rank = RANKS[depth - 1] if depth >= 1 else None
    if rank is None or RANK_INDEX[rank] < RANK_INDEX["class"]:
        return NOVELTY_BY_DEEPEST_RANK[None]
    return NOVELTY_BY_DEEPEST_RANK[rank]


@dataclass
class Query:
    rid: str
    lineage: Lineage
    group: str
    seq: str


@dataclass
class Trial:
    """One query tested with one hiding level."""

    query: str
    group: str
    genus: str
    hidden: str  # 'self', 'species', 'genus', ...
    truth_depth: int  # finest named rank shared with any remaining reference
    best_identity: float | None
    best_ref: str = ""
    second_pass: bool = False

    @property
    def score(self) -> float:
        return self.best_identity if self.best_identity is not None else 0.0


@dataclass
class CalibrateParams:
    per_group: int = 300  # query species per algal group
    seed: int = 1
    first_pass_targets: int = 1000
    min_remaining: int = 50  # fewer surviving hits than this (from a full list) triggers a second pass
    blast_task: str = "dc-megablast"
    max_target_seqs: int = 250  # second pass, after the hidden taxon is removed
    min_query_cov: float = 0.7  # as in the pipeline
    evalue: float = 1e-20
    threads: int = 4
    max_ambiguous: float = 0.01
    groups: Sequence[str] | None = None


# ---------------------------------------------------------------- selection


def select_queries(ref: RefSet, p: CalibrateParams, log: Callable[[str], None] = print) -> list[Query]:
    """One query per named species, up to p.per_group per algal group,
    taken round-robin over genera so big genera do not dominate."""
    lo, hi = QUERY_LENGTH.get(ref.marker, (0, 10**9))
    by_species: dict[tuple[str, ...], tuple[str, Lineage, str]] = {}
    for header, seq in read_fasta(ref.fasta):
        rid = seq_id(header)
        lin = ref.taxonomy.get(rid)
        if lin is None or not (lo <= len(seq) <= hi):
            continue
        group = algal_group(lin)
        if group is None or (p.groups and group not in p.groups):
            continue
        if is_placeholder(lin[-1]) or is_placeholder(lin[-2]):
            continue
        n_amb = sum(1 for c in seq if c not in "ACGT")
        if n_amb > p.max_ambiguous * len(seq):
            continue
        key = lin
        if key not in by_species or len(seq) > len(by_species[key][2]):
            by_species[key] = (rid, lin, seq)
    rng = random.Random(p.seed)
    per_group_genus: dict[str, dict[tuple[str, ...], list[Query]]] = defaultdict(lambda: defaultdict(list))
    for rid, lin, seq in by_species.values():
        g = algal_group(lin)
        per_group_genus[g][lin[:-1]].append(Query(rid, lin, g, seq))
    chosen: list[Query] = []
    for group in sorted(per_group_genus):
        genera = per_group_genus[group]
        pools = [sorted(v, key=lambda q: q.rid) for _, v in sorted(genera.items())]
        for pool in pools:
            rng.shuffle(pool)
        rng.shuffle(pools)
        taken: list[Query] = []
        while len(taken) < p.per_group and any(pools):
            for pool in pools:
                if pool and len(taken) < p.per_group:
                    taken.append(pool.pop())
        log(f"  {group}: {len(taken)} query species from {len(genera)} genera")
        chosen.extend(taken)
    return chosen


# -------------------------------------------------------------------- BLAST


class CalibrationDB:
    """A copy of the reference FASTA with short ids (r0, r1, ...) and parsed
    seqids, so that taxa can be hidden with -negative_seqidlist."""

    def __init__(self, ref: RefSet, work: Path, tools: Toolbox):
        self.ref = ref
        self.tools = tools
        # Everything BLAST touches stays in this folder and is passed by bare
        # name; if its path has a space, use the space-free scratch folder
        # instead (see tools.run_blast for why).
        work = Path(work)
        if _needs_staging(work):
            work = Path(tempfile.mkdtemp(prefix="calib_", dir=scratch_root()))
        self.work = work
        self.work.mkdir(parents=True, exist_ok=True)
        self.ids: list[str] = []
        fasta = self.work / "calib_db.fasta"
        with open(fasta, "w", encoding="utf-8", newline="\n") as fh:
            for header, seq in read_fasta(ref.fasta):
                rid = seq_id(header)
                if rid not in ref.taxonomy:
                    continue
                fh.write(f">lcl|r{len(self.ids)}\n{seq}\n")
                self.ids.append(rid)
        self.short = {rid: f"r{i}" for i, rid in enumerate(self.ids)}
        # Version 4 with parsed seqids: no LMDB index (see tools.makeblastdb),
        # and -negative_seqidlist still works.
        run([tools.find("makeblastdb"), "-in", fasta.name, "-dbtype", "nucl", "-parse_seqids",
             "-blastdb_version", "4", "-title", "calib_db", "-out", "calib_db"], cwd=self.work)

    def search(
        self,
        queries: dict[str, str],
        p: CalibrateParams,
        max_targets: int,
        hide: Iterable[str] = (),
        tag: str = "q",
    ) -> dict[str, list[tuple[str, float, float]]]:
        """BLAST `queries` (id -> seq); return id -> [(ref id, pident, qcov)]."""
        qfile = self.work / f"{tag}.fasta"
        write_fasta(qfile, queries.items())
        out = self.work / f"{tag}.tsv"
        cmd = [
            self.tools.find("blastn"), "-task", p.blast_task, "-query", qfile.name, "-db", "calib_db",
            "-outfmt", "6 qseqid sseqid pident length qstart qend bitscore qlen",
            "-max_target_seqs", str(max_targets), "-max_hsps", "1", "-evalue", str(p.evalue),
            "-num_threads", str(p.threads), "-out", out.name,
        ]
        hide = list(hide)
        if hide:
            neg = self.work / f"{tag}.neg.txt"
            neg.write_text("\n".join(self.short[h] for h in hide) + "\n", encoding="utf-8")
            cmd += ["-negative_seqidlist", neg.name]
        run(cmd, cwd=self.work)
        hits: dict[str, list[tuple[str, float, float]]] = {q: [] for q in queries}
        for line in out.read_text(encoding="utf-8").splitlines():
            f = line.split("\t")
            if len(f) < 8:
                continue
            # 'r12', 'lcl|r12' or 'gb|r12|' depending on the BLAST version.
            m = _SHORT_ID.search(f[1])
            if m is None:
                raise ValueError(f"unexpected subject id in BLAST output: {f[1]}")
            idx = int(m.group(1))
            qcov = (abs(int(f[5]) - int(f[4])) + 1) / int(f[7])
            hits[f[0]].append((self.ids[idx], float(f[2]), qcov))
        for name in (qfile, out):
            name.unlink(missing_ok=True)
        return hits


# ------------------------------------------------------------------- trials


def _prefix_counts(taxonomy: dict[str, Lineage]) -> dict[tuple[str, ...], int]:
    counts: dict[tuple[str, ...], int] = defaultdict(int)
    for lin in taxonomy.values():
        for d in range(1, len(lin) + 1):
            counts[lin[:d]] += 1
    return counts


def truth_depth(query: Lineage, hidden_depth: int | None, counts: dict[tuple[str, ...], int]) -> int:
    """Finest named rank the query shares with a reference that is not hidden.

    hidden_depth None hides the query record only; otherwise every reference
    sharing the query's first `hidden_depth` ranks is hidden.
    """
    top = len(query) if hidden_depth is None else hidden_depth - 1
    hidden = 1 if hidden_depth is None else counts.get(query[:hidden_depth], 0)
    for d in range(top, 0, -1):
        if named_depth(query, d) and counts.get(query[:d], 0) - hidden > 0:
            return d
    return 0


def run_trials(
    ref: RefSet,
    queries: list[Query],
    tools: Toolbox,
    work: Path,
    p: CalibrateParams,
    log: Callable[[str], None] = print,
) -> list[Trial]:
    db = CalibrationDB(ref, work, tools)
    counts = _prefix_counts(ref.taxonomy)
    log(f"  first pass: {len(queries)} queries, up to {p.first_pass_targets} hits each")
    first: dict[str, list[tuple[str, float, float]]] = {}
    chunk = 200
    for i in range(0, len(queries), chunk):
        part = {q.rid: q.seq for q in queries[i:i + chunk]}
        first.update(db.search(part, p, p.first_pass_targets, tag=f"first{i}"))
        log(f"    {min(i + chunk, len(queries))}/{len(queries)}")

    trials: list[Trial] = []
    redo: dict[tuple[str, ...], list[tuple[Query, int]]] = defaultdict(list)
    for q in queries:
        hits = first[q.rid]
        saturated = len(hits) >= p.first_pass_targets
        for level in HIDE_LEVELS:
            hd = None if level is None else RANK_INDEX[level] + 1
            if hd is not None and not named_depth(q.lineage, hd):
                continue
            t = truth_depth(q.lineage, hd, counts)
            if level is None:
                remaining = [h for h in hits if h[0] != q.rid]
            else:
                remaining = [h for h in hits if prefix_len(q.lineage, ref.taxonomy[h[0]]) < hd]
            if saturated and len(remaining) < p.min_remaining and hd is not None:
                redo[q.lineage[:hd]].append((q, len(trials)))
            trials.append(_trial(q, level, t, remaining, p))

    if redo:
        log(f"  second pass: {sum(len(v) for v in redo.values())} trials in {len(redo)} hidden taxa")
        members: dict[tuple[str, ...], list[str]] = defaultdict(list)
        wanted = set(redo)
        for rid, lin in ref.taxonomy.items():
            for d in range(1, len(lin) + 1):
                if lin[:d] in wanted:
                    members[lin[:d]].append(rid)
        for k, (prefix, items) in enumerate(sorted(redo.items())):
            qs = {q.rid: q.seq for q, _ in items}
            hits2 = db.search(qs, p, p.max_target_seqs, hide=members[prefix], tag=f"second{k}")
            for q, idx in items:
                old = trials[idx]
                new = _trial(q, old.hidden if old.hidden != "self" else None, old.truth_depth, hits2[q.rid], p)
                new.second_pass = True
                trials[idx] = new
    return trials


def _trial(q: Query, level: str | None, t: int, hits: list[tuple[str, float, float]], p: CalibrateParams) -> Trial:
    valid = [h for h in hits if h[2] >= p.min_query_cov]
    best = max(valid, key=lambda h: h[1]) if valid else None
    return Trial(
        query=q.rid,
        group=q.group,
        genus=";".join(q.lineage[:-1]),
        hidden=level or "self",
        truth_depth=t,
        best_identity=round(best[1], 3) if best else None,
        best_ref=best[0] if best else "",
    )


# ------------------------------------------------------------------ fitting

Chooser = Callable[[Trial], Thresholds]

# A lineage gets its own thresholds only with at least this many query species.
MIN_GROUP_QUERIES = 40


def _rank_defined(t: Trial, rank: str) -> bool:
    """'Shares this rank' is well defined only when the query's own name at
    that rank is real (species is always named for queries)."""
    d = RANK_INDEX[rank] + 1
    lin = t.genus.split(";")
    return d > len(lin) or not is_placeholder(lin[d - 1])


def _labelled(trials: Iterable[Trial], rank: str) -> list[tuple[float, bool, str]]:
    """(identity, shares-this-rank, group) for the trials where that is defined."""
    d = RANK_INDEX[rank] + 1
    return [(t.score, t.truth_depth >= d, t.group) for t in trials if _rank_defined(t, rank)]


def _fit_points(trials: Iterable[Trial], rank: str) -> list[tuple[float, bool, str]]:
    """Points for fitting one rank's cut-off: positives are tests whose closest
    remaining relative shares exactly this rank (not a finer one), so the
    cut-off reflects same-rank pairs and not the mix of hiding levels;
    negatives are tests with no relative at this rank."""
    d = RANK_INDEX[rank] + 1
    return [(t.score, t.truth_depth >= d, t.group) for t in trials
            if _rank_defined(t, rank) and t.truth_depth <= d]


def balanced_accuracy(points: list[tuple[float, bool, str]], threshold: float) -> float | None:
    """Balanced accuracy of 'identity >= threshold' with every group weighted
    equally within the positive and within the negative class."""
    tpr = _group_rate(points, threshold, True)
    tnr = _group_rate(points, threshold, False)
    if tpr is None or tnr is None:
        return None
    return (tpr + tnr) / 2


def _group_rate(points, threshold, positive: bool) -> float | None:
    per: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    for s, y, g in points:
        if y != positive:
            continue
        per[g][1] += 1
        if (s >= threshold) == positive:
            per[g][0] += 1
    if not per:
        return None
    return sum(c / n for c, n in per.values()) / len(per)


def fit_threshold(points: list[tuple[float, bool, str]], lo: float = 70.0, hi: float = 100.0,
                  step: float = 0.1) -> tuple[float, float]:
    """Threshold on a 0.1% grid that maximises balanced accuracy; ties go to
    the middle of the longest best plateau. Returns (threshold, accuracy)."""
    grid = [round(lo + i * step, 1) for i in range(int(round((hi - lo) / step)) + 1)]
    scored = [(t, balanced_accuracy(points, t)) for t in grid]
    scored = [(t, s) for t, s in scored if s is not None]
    if not scored:
        raise ValueError("need both positive and negative examples to fit a threshold")
    best = max(s for _, s in scored)
    plateau = [t for t, s in scored if s >= best - 1e-9]
    runs, cur = [], [plateau[0]]
    for t in plateau[1:]:
        if abs(t - cur[-1] - step) < 1e-6:
            cur.append(t)
        else:
            runs.append(cur)
            cur = [t]
    runs.append(cur)
    longest = max(runs, key=len)
    return round(longest[len(longest) // 2], 1), best


def fit_conservative(points: list[tuple[float, bool, str]], keep: float = 0.9, lo: float = 70.0,
                     step: float = 0.1) -> float:
    """Highest threshold that still keeps `keep` of the true relatives above
    it (lineages weighted equally): 'no relative at this rank' is claimed only
    when the identity is lower than (1 - keep) of real same-rank pairs."""
    t = 100.0
    while t >= lo - 1e-9:
        rate = _group_rate(points, t, True)
        if rate is None:
            raise ValueError("need positive examples to fit a threshold")
        if rate >= keep:
            return round(t, 1)
        t = round(t - step, 1)
    return lo


# How thresholds are chosen. 'conservative' (the default) holds the rate of
# false novelty claims at each rank to about 1 - keep; 'balanced' weighs
# false and missed novelty equally.
OBJECTIVES = ("conservative", "balanced")


# A rank needs this many tests on each side it uses (relatives present for
# 'conservative', both sides for 'balanced') to get a value of its own.
MIN_RANK_TESTS = 20


def fit_thresholds(trials: list[Trial], objective: str = "conservative", keep: float = 0.9,
                   fallback: Thresholds | None = None, notes: list[str] | None = None) -> Thresholds:
    """Fit every rank. A rank with too few tests (for example when the
    lineage's orders are all unnamed in the references) takes its value from
    `fallback`; without a fallback that is an error."""
    if objective not in OBJECTIVES:
        raise ValueError(f"objective must be one of {OBJECTIVES}")
    vals = {}
    fitted: set[str] = set()
    for rank in SCORED_RANKS:
        pts = _fit_points(trials, rank)
        n_pos = sum(1 for _, y, _ in pts if y)
        n_neg = len(pts) - n_pos
        if n_pos < MIN_RANK_TESTS or (objective == "balanced" and n_neg < MIN_RANK_TESTS):
            if fallback is None:
                raise ValueError(f"too few tests to fit the {rank} threshold")
            vals[rank] = fallback.for_rank(rank)
            if notes is not None:
                notes.append(f"{rank}: too few tests ({n_pos} with a relative, {n_neg} without), kept {vals[rank]}")
        elif objective == "balanced":
            vals[rank], _ = fit_threshold(pts)
            fitted.add(rank)
        else:
            vals[rank] = fit_conservative(pts, keep)
            fitted.add(rank)
    return Thresholds.from_dict(_monotone(vals, fitted))


def _monotone(vals: dict[str, float], fitted: set[str], step: float = 0.1) -> dict[str, float]:
    """Make the cut-offs strictly decrease from species to class.

    Fitted ranks that come out in the wrong order cannot be told apart by
    this marker; they are pooled to their mean (pool-adjacent-violators)
    rather than pushed down one by one, which would make the coarsest rank
    absorb the whole error. A rank that fell back to another set's value is
    then clipped between its fitted neighbours, so a fallback does not drag
    fitted ranks along with it. Finally ties are spread by `step`; when two
    or more fallback ranks sit directly above a fitted rank with too little
    room between them, that last step can still lower the fitted rank by a
    multiple of `step` (it does not happen with the shipped PR2 data)."""
    order = list(SCORED_RANKS)
    fit_ranks = [r for r in order if r in fitted]
    # Pool adjacent violators over fitted ranks (non-increasing target).
    blocks: list[list] = []  # [sum, count, ranks]
    for r in fit_ranks:
        blocks.append([vals[r], 1, [r]])
        while len(blocks) > 1 and blocks[-2][0] / blocks[-2][1] < blocks[-1][0] / blocks[-1][1]:
            b = blocks.pop()
            blocks[-1][0] += b[0]
            blocks[-1][1] += b[1]
            blocks[-1][2] += b[2]
    out = dict(vals)
    for total, n, ranks in blocks:
        mean = total / n
        for k, r in enumerate(ranks):  # centre a ladder of `step` on the mean
            out[r] = round(mean + step * ((n - 1) / 2 - k), 1)
    # Clip fallback ranks between their nearest fitted neighbours.
    for i, r in enumerate(order):
        if r in fitted:
            continue
        finer = [out[x] for x in order[:i] if x in fitted]
        coarser = [out[x] for x in order[i + 1:] if x in fitted]
        hi = finer[-1] - step if finer else 100.0
        lo = coarser[0] + step if coarser else 0.0
        if lo <= hi:
            out[r] = round(min(max(out[r], lo), hi), 1)
    prev = 100.0 + step
    for r in order:
        out[r] = round(min(out[r], prev - step), 1)
        prev = out[r]
    return out


def fit_grouped(trials: list[Trial], min_queries: int = MIN_GROUP_QUERIES, objective: str = "conservative",
                keep: float = 0.9, base: Thresholds | None = None,
                notes: list[str] | None = None) -> tuple[Thresholds, dict[str, Thresholds]]:
    """Pooled thresholds (ranks without enough tests keep `base`), plus
    thresholds of their own for the lineages with at least `min_queries`
    query species (ranks without enough tests take the pooled value)."""
    pooled = fit_thresholds(trials, objective, keep, fallback=base, notes=notes)
    by_group: dict[str, Thresholds] = {}
    for g in sorted({t.group for t in trials}):
        sub = [t for t in trials if t.group == g]
        if len({t.query for t in sub}) < min_queries:
            continue
        try:
            by_group[g] = fit_thresholds(sub, objective, keep, fallback=pooled)
        except ValueError:
            continue
    return pooled, by_group


def chooser(pooled: Thresholds, by_group: dict[str, Thresholds] | None = None) -> Chooser:
    by_group = by_group or {}
    return lambda t: by_group.get(t.group, pooled)


# --------------------------------------------------------------- evaluation


def expected_call(t: Trial) -> str | None:
    """Correct novelty call, or None when an unnamed rank makes it ambiguous."""
    lin = t.genus.split(";")
    d = t.truth_depth
    # If the next finer rank than the shared one is a placeholder in the
    # query, we cannot tell whether the closest reference "really" shares it.
    if d < len(lin) and d >= RANK_INDEX["class"] + 1 and is_placeholder(lin[d]):
        return None
    return novelty_for_depth(d)


def _call(t: Trial, th: Thresholds) -> str:
    return th.novelty(t.score) if t.best_identity is not None else "new_class_or_deeper"


def evaluate(trials: list[Trial], choose: Chooser | Thresholds) -> dict:
    """Per-rank balanced accuracy, exact-call accuracy and novelty error rates."""
    if isinstance(choose, Thresholds):
        choose = chooser(choose)
    res: dict = {"ranks": {}, "groups": {}}
    for rank in SCORED_RANKS:
        pts = [(1.0 if t.score >= choose(t).for_rank(rank) else 0.0, t.truth_depth >= RANK_INDEX[rank] + 1, t.group)
               for t in trials if _rank_defined(t, rank)]
        res["ranks"][rank] = {
            "balanced_accuracy": _r(balanced_accuracy(pts, 0.5)),
            "sensitivity": _r(_group_rate(pts, 0.5, True)),
            "specificity": _r(_group_rate(pts, 0.5, False)),
            "n": len(pts),
        }
    res["overall"] = _call_stats(trials, choose)
    for g in sorted({t.group for t in trials}):
        res["groups"][g] = _call_stats([t for t in trials if t.group == g], choose)
    return res


def _call_stats(trials: list[Trial], choose: Chooser) -> dict:
    exact = n = within_one = over_two = 0
    # Over-calling: a genus-mate remains but the call says new genus or deeper.
    over_n = over = 0
    # Under-calling: nothing in the genus remains but the call says known or new species.
    under_n = under = 0
    # Precision of "new genus or deeper" claims.
    claims = claims_ok = 0
    g = RANK_INDEX["genus"] + 1
    ng = NOVELTY_ORDER.index("new_genus_candidate")
    for t in trials:
        ci = NOVELTY_ORDER.index(_call(t, choose(t)))
        exp = expected_call(t)
        if exp is not None:
            n += 1
            ei = NOVELTY_ORDER.index(exp)
            exact += ci == ei
            within_one += abs(ci - ei) <= 1
            over_two += ci - ei >= 2
        if t.truth_depth >= g:
            over_n += 1
            over += ci >= ng
        else:
            under_n += 1
            under += ci < ng
        if ci >= ng:
            claims += 1
            claims_ok += t.truth_depth < g
    return {
        "trials": len(trials),
        "exact_call_accuracy": _r(exact / n if n else None),
        "within_one_step": _r(within_one / n if n else None),
        "two_or_more_steps_too_novel": _r(over_two / n if n else None),
        "false_new_genus_rate": _r(over / over_n if over_n else None),
        "missed_new_genus_rate": _r(under / under_n if under_n else None),
        "new_genus_claim_precision": _r(claims_ok / claims if claims else None),
    }


def _r(x: float | None) -> float | None:
    return None if x is None else round(x, 4)


def genus_fold(t: Trial) -> int:
    return zlib.crc32(t.genus.encode("utf-8")) % 2


@dataclass
class CalibrationResult:
    marker: str
    objective: str
    keep: float
    other_thresholds: dict
    thresholds: Thresholds
    by_group: dict[str, Thresholds]
    cross_validated: dict
    in_sample: dict
    old: dict
    old_thresholds: Thresholds
    n_queries: int
    n_trials: int
    queries_per_group: dict[str, int] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)
    current_scored: dict | None = None

    def to_dict(self) -> dict:
        return {
            "marker": self.marker,
            "objective": self.objective,
            "keep": self.keep,
            "thresholds": self.thresholds.as_dict(),
            "thresholds_by_group": {g: th.as_dict() for g, th in self.by_group.items()},
            "old_thresholds": self.old_thresholds.as_dict(),
            "n_queries": self.n_queries,
            "queries_per_group": self.queries_per_group,
            "n_trials": self.n_trials,
            "cross_validated": self.cross_validated,
            "in_sample": self.in_sample,
            "old_thresholds_scored": self.old,
            "current_thresholds_scored_in_sample": self.current_scored,
            "other_objective_thresholds": self.other_thresholds,
            "notes": self.notes,
        }

    def threshold_file_entry(self) -> dict:
        d = self.thresholds.as_dict()
        if self.by_group:
            d["by_group"] = {g: th.as_dict() for g, th in self.by_group.items()}
        return d


def calibrate(trials: list[Trial], marker: str, old: Thresholds, n_queries: int,
              min_group_queries: int = MIN_GROUP_QUERIES, objective: str = "conservative",
              keep: float = 0.9,
              current: tuple[Thresholds, dict[str, Thresholds]] | None = None) -> CalibrationResult:
    """Fit and score thresholds. `old` is the baseline compared against (the
    rule of thumb) and fills ranks without enough tests; `current`, if given,
    is what the reference uses now, scored as well."""
    notes: list[str] = []
    pooled, by_group = fit_grouped(trials, min_group_queries, objective, keep, base=old, notes=notes)
    # Two-fold cross-validation, split by genus, of three schemes: the old
    # thresholds, one pooled set, and pooled plus per-lineage sets.
    folds = [[t for t in trials if genus_fold(t) == k] for k in (0, 1)]
    held_pooled, held_grouped = [], []
    for k in (0, 1):
        train, test = folds[k], folds[1 - k]
        p_k, g_k = fit_grouped(train, min_group_queries, objective, keep, base=old)
        held_pooled.append((test, chooser(p_k), p_k))
        held_grouped.append((test, chooser(p_k, g_k), p_k))
    cv = {
        "pooled": _pool_cv(held_pooled),
        "by_group": _pool_cv(held_grouped),
        "old": evaluate([t for f in folds for t in f], old),
    }
    current_scored = None
    if current is not None:
        # Lineage taken from the query here; the pipeline takes it from the
        # best hit, which is nearly always the same lineage.
        current_scored = evaluate(trials, chooser(*current))
    # The other objective, for comparison.
    other = "balanced" if objective == "conservative" else "conservative"
    held_other = []
    for k in (0, 1):
        p_k, g_k = fit_grouped(folds[k], min_group_queries, other, keep, base=old)
        held_other.append((folds[1 - k], chooser(p_k, g_k), p_k))
    cv[f"{other}_by_group"] = _pool_cv(held_other)
    other_pooled, other_groups = fit_grouped(trials, min_group_queries, other, keep, base=old)
    return CalibrationResult(
        marker=marker,
        objective=objective,
        keep=keep,
        other_thresholds={"objective": other, **thresholds_to_dict(other_pooled, other_groups)},
        thresholds=pooled,
        by_group=by_group,
        cross_validated=cv,
        in_sample=evaluate(trials, chooser(pooled, by_group)),
        old=evaluate(trials, old),
        current_scored=current_scored,
        old_thresholds=old,
        n_queries=n_queries,
        n_trials=len(trials),
        notes=notes,
        queries_per_group={g: len({t.query for t in trials if t.group == g}) for g in sorted({t.group for t in trials})},
    )


def _pool_cv(parts: list[tuple[list[Trial], Chooser, Thresholds]]) -> dict:
    """Score each held-out fold with what was fitted on the other fold, pooled."""
    lookup = {}
    for test, choose, _ in parts:
        for t in test:
            lookup[id(t)] = choose
    trials = [t for test, _, _ in parts for t in test]
    res = evaluate(trials, lambda t: lookup[id(t)](t))
    for rank in SCORED_RANKS:
        res["ranks"][rank]["fold_thresholds"] = [th.for_rank(rank) for _, _, th in parts]
    return res


# ------------------------------------------------------------------- output


def write_trials(path: Path, trials: list[Trial], ref: RefSet) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("query\tgroup\tquery_lineage\thidden\ttruth_rank\tbest_identity\tbest_ref\tbest_ref_lineage\tsecond_pass\n")
        for t in trials:
            lin = ";".join(ref.taxonomy[t.query])
            truth = RANKS[t.truth_depth - 1] if t.truth_depth else "none"
            bl = ";".join(ref.taxonomy[t.best_ref]) if t.best_ref else ""
            bi = "" if t.best_identity is None else f"{t.best_identity:.3f}"
            fh.write(f"{t.query}\t{t.group}\t{lin}\t{t.hidden}\t{truth}\t{bi}\t{t.best_ref}\t{bl}\t{int(t.second_pass)}\n")


def read_trials(path: Path) -> list[Trial]:
    out = []
    with open(path, encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\r\n").split("\t")
            lin = f[2].split(";")
            out.append(Trial(
                query=f[0], group=f[1], genus=";".join(lin[:-1]), hidden=f[3],
                truth_depth=0 if f[4] == "none" else RANK_INDEX[f[4]] + 1,
                best_identity=float(f[5]) if f[5] else None, best_ref=f[6], second_pass=f[8] == "1",
            ))
    return out


def identity_summary(trials: list[Trial]) -> dict[str, dict[str, dict[str, float]]]:
    """Median and 5th/95th percentile of best identity per group and truth rank."""
    out: dict[str, dict[str, dict[str, float]]] = {}
    buckets: dict[tuple[str, str], list[float]] = defaultdict(list)
    for t in trials:
        truth = RANKS[t.truth_depth - 1] if t.truth_depth else "none"
        if t.best_identity is not None:
            buckets[(t.group, truth)].append(t.best_identity)
            buckets[("all", truth)].append(t.best_identity)
    for (g, truth), vals in buckets.items():
        vals.sort()
        q = lambda f: vals[min(len(vals) - 1, int(f * (len(vals) - 1) + 0.5))]  # noqa: E731
        out.setdefault(g, {})[truth] = {"n": len(vals), "p05": q(0.05), "median": q(0.5), "p95": q(0.95)}
    return out


def save_result(out_dir: Path, result: CalibrationResult, trials: list[Trial]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    d = result.to_dict()
    d["identity_by_truth_rank"] = identity_summary(trials)
    (out_dir / f"calibration_{result.marker}.json").write_text(json.dumps(d, indent=2) + "\n", encoding="utf-8")
    th_file = out_dir / "thresholds.json"
    existing = json.loads(th_file.read_text(encoding="utf-8")) if th_file.exists() else {}
    existing[result.marker] = result.threshold_file_entry()
    th_file.write_text(json.dumps(existing, indent=2) + "\n", encoding="utf-8")
