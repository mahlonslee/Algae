"""Tell a new lineage from an artefact when the best full-length identity is low.

A low identity to the closest reference is the evidence for every novelty
call, but two things that are not new lineages produce it too:

* A chimera. Conserved stretches of 18S and rbcL are shared by unrelated
  algae, so a metagenome assembler can join the 5' half of one species' gene
  to the 3' half of another's. Each half matches a known species closely; the
  whole matches nothing.
* A reference that is too short. Hits covering under 70% of the query do not
  count towards the best identity (short V4 clones would inflate it), so when
  the right species has only a partial record, a more distant species with a
  full one becomes the "closest reference".

The check: search overlapping windows of the query, take each window's best
references as possible parents, align the whole query to them, and look for

* a breakpoint where one parent is clearly better on the left and another
  clearly better on the right, and the two together explain the query far
  better than the best single reference (`possible_chimera`), or
* one reference that matches much better than the best hit over the part it
  covers, and stops only because the record itself ends
  (`closer_partial_reference`).

Nothing is removed and no novelty call is changed; the placement is flagged.
A chimera with a parent that is itself far from every reference is missed.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .fasta import write_fasta
from .refdb import RefSet
from .taxonomy import RANK_INDEX
from .tools import Toolbox, makeblastdb, run_blast

WINDOW = 300
STEP = 150
PARENTS_PER_WINDOW = 2
END_SLACK = 20  # an alignment ending this close to the reference's end stopped because the record did

UNKNOWN, MISMATCH, MATCH = -1, 0, 1


@dataclass
class MosaicParams:
    min_side: int = 100  # nt on each side of a breakpoint
    min_side_gain: int = 8  # matches each parent must win by on its own side
    # Points two parents must add over the best single reference. Of 136 real algal sequences
    # (18S and rbcL, 650 to 2,000 nt, own genus hidden) none gained more than 2.0; 117 of 122
    # made-up joins of two genera gained at least 2.5.
    min_identity_gain: float = 2.5
    min_two_parent_identity: float = 92.0  # not higher: loci carry unaligned flanks, and some have three parents
    min_partial_len: int = 300  # nt a short reference must cover
    min_partial_identity: float = 97.0
    min_partial_gain: float = 3.0  # points it must beat the best hit by, over the same stretch
    threads: int = 4


@dataclass
class MosaicResult:
    chimera: bool = False
    left_ref: str = ""
    right_ref: str = ""
    breakpoint: int = 0  # query bases before the join
    two_parent_identity: float | None = None
    one_parent_identity: float | None = None
    partial_ref: str = ""
    partial_identity: float | None = None
    partial_length: int = 0


def windows(seq: str, size: int = WINDOW, step: int = STEP) -> list[tuple[int, str]]:
    """(start, bases) of overlapping windows; the last one ends at the end."""
    if len(seq) <= size:
        return [(0, seq)]
    starts = list(range(0, len(seq) - size, step)) + [len(seq) - size]
    return [(s, seq[s:s + size]) for s in starts]


def window_hits(queries: dict[str, str], ref: RefSet, tools: Toolbox, work: Path, threads: int = 4,
                max_targets: int = 25) -> dict[str, list[list[str]]]:
    """Per query, per window: reference ids, best first (identity, then score)."""
    n_windows = {q: windows(s) for q, s in queries.items()}
    qfile, out = work / f"{ref.marker}_windows.fasta", work / f"{ref.marker}_windows.tsv"
    write_fasta(qfile, ((f"{q}@{i}", w) for q, ws in n_windows.items() for i, (_, w) in enumerate(ws)))
    run_blast(tools, "blastn", ref.db, qfile, out, [
        "-task", "megablast", "-word_size", "28", "-outfmt", "6 qseqid sseqid pident qstart qend qlen bitscore",
        "-max_target_seqs", str(max_targets), "-max_hsps", "1", "-evalue", "1e-20", "-num_threads", str(threads)])
    raw: dict[str, list[tuple[float, float, str]]] = {}
    for line in out.read_text(encoding="utf-8").splitlines():
        q, s, pid, qs, qe, qlen, bits = line.split("\t")
        if (int(qe) - int(qs) + 1) >= 0.8 * int(qlen) and s in ref.taxonomy:
            raw.setdefault(q, []).append((float(pid), float(bits), s))
    return {q: [[s for _, _, s in sorted(raw.get(f"{q}@{i}", []), key=lambda t: (-t[0], -t[1], t[2]))]
                for i in range(len(ws))] for q, ws in n_windows.items()}


def match_vector(length: int, hsps: list[tuple[int, int, int, int, str, str]], ref_len: int) -> list[int]:
    """Per query base: MATCH, MISMATCH (also where nothing aligns) or UNKNOWN
    (past the end of the reference record). hsps are plus/plus
    (qstart, qend, sstart, send, qseq, sseq), best first, 1-based."""
    v = [MISMATCH] * length
    seen = [False] * length
    for qs, _, _, _, qseq, sseq in hsps:
        i = qs - 1
        for a, b in zip(qseq, sseq):
            if a == "-":
                continue
            if not seen[i]:
                seen[i] = True
                v[i] = MATCH if a == b else MISMATCH
            i += 1
    if hsps:
        first = min(hsps, key=lambda h: h[0])
        last = max(hsps, key=lambda h: h[1])
        if first[2] <= END_SLACK:
            v[:first[0] - 1] = [UNKNOWN] * (first[0] - 1)
        if last[3] > ref_len - END_SLACK:
            v[last[1]:] = [UNKNOWN] * (length - last[1])
    return v


def _identity(v: list[int]) -> float:
    """Percent of all query bases matched; unknown bases count as unmatched."""
    return 100.0 * v.count(MATCH) / len(v)


def judge(vectors: dict[str, list[int]], genus: dict[str, tuple[str, ...]], best_ref: str,
          p: MosaicParams | None = None) -> MosaicResult:
    """Decide from the match vectors of the candidate parents."""
    p = p or MosaicParams()
    res = MosaicResult()
    refs = sorted(vectors)
    if not refs:
        return res
    n = len(vectors[refs[0]])
    single = max(_identity(v) for v in vectors.values())
    res.one_parent_identity = round(single, 2)
    best_two = -1.0
    for a in refs:
        for b in refs:
            if genus[a] == genus[b]:
                continue
            va, vb = vectors[a], vectors[b]
            # left[k]: how many more of the first k bases a matches than b, where b has sequence.
            left = [0] * (n + 1)
            right = [0] * (n + 1)
            ma = [0] * (n + 1)
            mb = [0] * (n + 1)
            for i in range(n):
                left[i + 1] = left[i] + ((va[i] == MATCH) - vb[i] if vb[i] != UNKNOWN else 0)
                ma[i + 1] = ma[i] + (va[i] == MATCH)
            for i in range(n - 1, -1, -1):
                right[i] = right[i + 1] + ((vb[i] == MATCH) - va[i] if va[i] != UNKNOWN else 0)
                mb[i] = mb[i + 1] + (vb[i] == MATCH)
            for k in range(p.min_side, n - p.min_side + 1):
                if left[k] < p.min_side_gain or right[k] < p.min_side_gain:
                    continue
                two = 100.0 * (ma[k] + mb[k]) / n
                if two > best_two:
                    best_two = two
                    res.left_ref, res.right_ref, res.breakpoint = a, b, k
    if best_two >= 0:
        res.two_parent_identity = round(best_two, 2)
        res.chimera = best_two >= p.min_two_parent_identity and best_two - single >= p.min_identity_gain
    base = vectors.get(best_ref)
    if base is not None:
        for r in refs:
            known = [i for i, x in enumerate(vectors[r]) if x != UNKNOWN]
            if r == best_ref or len(known) == n or len(known) < p.min_partial_len:
                continue
            ident = 100.0 * sum(vectors[r][i] == MATCH for i in known) / len(known)
            same = 100.0 * sum(base[i] == MATCH for i in known) / len(known)
            if ident >= p.min_partial_identity and ident - same >= p.min_partial_gain \
                    and (res.partial_identity is None or ident > res.partial_identity):
                res.partial_ref, res.partial_length = r, len(known)
                res.partial_identity = round(ident, 2)
    return res


def parent_vectors(queries: dict[str, str], parents: dict[str, list[str]], ref: RefSet, tools: Toolbox,
                   work: Path, threads: int = 4) -> dict[str, dict[str, list[int]]]:
    """Align each query to its candidate parents and return the match vectors."""
    wanted = {r for rs in parents.values() for r in rs}
    if not wanted:
        return {q: {} for q in queries}
    seqs = ref.sequences(wanted)
    db = work / f"{ref.marker}_parents"
    db.mkdir(parents=True, exist_ok=True)
    write_fasta(db / "parents.fasta", sorted(seqs.items()))
    makeblastdb(tools, db / "parents.fasta", db / "parents", "nucl")
    qfile, out = work / f"{ref.marker}_mosaic.fasta", work / f"{ref.marker}_mosaic.tsv"
    write_fasta(qfile, queries.items())
    run_blast(tools, "blastn", db / "parents", qfile, out, [
        "-task", "blastn", "-strand", "plus", "-dust", "no",
        "-outfmt", "6 qseqid sseqid qstart qend sstart send slen qseq sseq bitscore",
        "-max_target_seqs", str(max(500, len(seqs))), "-evalue", "1e-10", "-num_threads", str(threads)])
    hsps: dict[tuple[str, str], list] = {}
    for line in out.read_text(encoding="utf-8").splitlines():
        f = line.split("\t")
        if f[1] in parents[f[0]]:
            hsps.setdefault((f[0], f[1]), []).append(
                (float(f[9]), (int(f[2]), int(f[3]), int(f[4]), int(f[5]), f[7].upper(), f[8].upper())))
    result: dict[str, dict[str, list[int]]] = {q: {} for q in queries}
    for (q, r), hs in hsps.items():
        hs.sort(key=lambda t: -t[0])
        result[q][r] = match_vector(len(queries[q]), [h for _, h in hs], len(seqs[r]))
    return result


def choose_parents(per_window: list[list[str]], best_ref: str) -> list[str]:
    picked = [best_ref] if best_ref else []
    for hits in per_window:
        picked.extend(hits[:PARENTS_PER_WINDOW])
    return list(dict.fromkeys(picked))


def check_mosaics(queries: dict[str, str], best_refs: dict[str, str], ref: RefSet, tools: Toolbox, work: Path,
                  params: MosaicParams | None = None) -> dict[str, MosaicResult]:
    """Run the check on several queries of one marker (id -> sequence)."""
    p = params or MosaicParams()
    if not queries:
        return {}
    hits = window_hits(queries, ref, tools, work, p.threads)
    parents = {q: choose_parents(hits[q], best_refs.get(q, "")) for q in queries}
    vectors = parent_vectors(queries, parents, ref, tools, work, p.threads)
    g = RANK_INDEX["genus"] + 1
    return {q: judge(vectors[q], {r: ref.taxonomy[r][:g] for r in vectors[q]}, best_refs.get(q, ""), p)
            for q in queries}
