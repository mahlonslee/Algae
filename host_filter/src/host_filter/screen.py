"""Screen contigs against one or more host sketches.

For each contig: how many of its sampled k-mers occur in each host sketch
(the containment of the contig in the host genome). A contig is called host
when at least `min_hits` sampled k-mers and at least `min_containment` of them
are in one host.

Containment tracks nucleotide identity steeply. With k = 21, a contig at 99%
identity to the reference keeps about 80% of its k-mers, at 97% about 53%, at
95% about 34% and at 90% about 11%. So this catches the host species itself
(or a very close relative) across coding and non-coding DNA alike, which the
protein votes in euk_qc cannot do for repeats and intergenic DNA; distant hosts
are left to those protein votes.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .sketch import Sketch, hash_sequence, pool_size, read_fasta_bytes

DEFAULT_MIN_CONTAINMENT = 0.3
DEFAULT_MIN_HITS = 3
GROUP_BP = 4_000_000

FASTA_SUFFIXES = (".fa", ".fna", ".fasta", ".fas", ".fsa", ".fa.gz", ".fna.gz", ".fasta.gz",
                  ".fas.gz", ".fsa.gz")
COLUMNS = ["contig", "bin", "length", "sampled", "host_hits", "containment", "host", "call", "all_hosts"]


@dataclass
class ContigResult:
    contig: str
    bin: str
    length: int
    sampled: int = 0            # distinct sampled k-mers, at the scale of the best host's sketch
    host_hits: int = 0
    containment: float | None = None
    host: str = ""
    call: str = "unassessed"
    all_hosts: str = ""         # name:hits/sampled for every host with a hit


def bin_name(path: Path) -> str:
    name = path.name
    for suf in sorted(FASTA_SUFFIXES, key=len, reverse=True):
        if name.lower().endswith(suf):
            return name[: -len(suf)]
    return path.stem


def find_fasta(paths) -> list[Path]:
    out = []
    for p in map(Path, paths):
        if p.is_dir():
            out.extend(sorted(q for q in p.iterdir() if q.is_file() and q.name.lower().endswith(FASTA_SUFFIXES)))
        elif p.is_file():
            out.append(p)
        elif any(ch in str(p) for ch in "*?["):
            found = sorted(q for q in p.parent.glob(p.name) if q.is_file())
            if not found:
                raise FileNotFoundError(f"no FASTA files match {p}")
            out.extend(found)
        else:
            raise FileNotFoundError(f"not found: {p}")
    return out


def _hash_group(task):
    group, k, limit = task
    return [(cid, list(set(hash_sequence(seq, k, limit)))) for cid, seq in group]


def _groups(files, k, limit, info):
    group, size = [], 0
    for f in files:
        b = bin_name(f)
        for cid, seq in read_fasta_bytes(f):
            if cid in info:
                raise ValueError(f"contig id {cid} occurs twice ({info[cid][0]} and {b}); "
                                 "contig ids must be unique across the files screened together")
            info[cid] = (b, len(seq))
            group.append((cid, seq))
            size += len(seq)
            if size >= GROUP_BP:
                yield group, k, limit
                group, size = [], 0
    if group:
        yield group, k, limit


def screen(files, sketches: list[Sketch], *, threads: int = 1,
           min_containment: float = DEFAULT_MIN_CONTAINMENT,
           min_hits: int = DEFAULT_MIN_HITS) -> list[ContigResult]:
    if not sketches:
        raise ValueError("no host sketches given")
    ks = {s.k for s in sketches}
    if len(ks) > 1:
        raise ValueError(f"host sketches were built with different k ({sorted(ks)}); rebuild them with one k")
    names = [s.name for s in sketches]
    if len(set(names)) != len(names):
        raise ValueError(f"host sketch names occur more than once: {names}")
    k = ks.pop()
    limit = max(s.limit for s in sketches)       # the finest scale asked for
    info: dict[str, tuple[str, int]] = {}
    per_contig: dict[str, list[int]] = {}

    tasks = _groups(files, k, limit, info)
    threads = pool_size(threads)
    if threads > 1:
        import multiprocessing as mp
        from itertools import islice
        with mp.get_context("spawn").Pool(threads) as pool:
            while True:
                batch = list(islice(tasks, threads * 2))
                if not batch:
                    break
                for part in pool.imap_unordered(_hash_group, batch):
                    per_contig.update(part)
    else:
        for t in tasks:
            per_contig.update(_hash_group(t))

    query = set()
    for vals in per_contig.values():
        query.update(vals)
    # set.intersection walks the sketch's array in C: fast even for a human genome
    hits_by_host = [(s, query.intersection(s.values)) for s in sketches]
    del query

    results = []
    for cid, (b, length) in info.items():
        vals = per_contig.get(cid, [])
        r = ContigResult(cid, b, length)
        best = None             # ((qualifies, containment, hits), name, sampled, hits, containment)
        parts = []
        for s, hits in hits_by_host:
            lim = s.limit
            sampled = hit = 0
            for v in vals:
                if (v >> 32) < lim:
                    sampled += 1
                    if v in hits:
                        hit += 1
            cont = hit / sampled if sampled else None
            if hit:
                parts.append(f"{s.name}:{hit}/{sampled}")
            # a host that passes the thresholds always beats one that does not: with sketches
            # at different scales, a coarse sketch can show 2/2 while a fine one shows 17/28
            ok = bool(sampled) and hit >= min_hits and cont >= min_containment
            key = (ok, cont if cont is not None else -1.0, hit)
            if best is None or key > best[0]:
                best = (key, s.name, sampled, hit, cont)
        _, name, sampled, hit, cont = best
        r.sampled, r.host_hits, r.containment = sampled, hit, cont
        r.host = name if hit else ""
        r.all_hosts = ",".join(parts)
        if best[0][0]:
            r.call = "host"
        elif not sampled:
            r.call = "unassessed"
        else:
            r.call = "clean"
        results.append(r)
    return results


def write_table(path: str | Path, results: list[ContigResult]) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in results:
            cont = "" if r.containment is None else f"{r.containment:.4f}"
            fh.write(f"{r.contig}\t{r.bin}\t{r.length}\t{r.sampled}\t{r.host_hits}\t{cont}\t"
                     f"{r.host}\t{r.call}\t{r.all_hosts}\n")


def read_table(path: str | Path) -> dict[str, ContigResult]:
    """The screen's TSV back as ContigResult per contig id."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        missing = [c for c in ("contig", "sampled", "host_hits", "containment", "host") if c not in idx]
        if missing:
            raise ValueError(f"{path}: not a host_filter screen table (missing {missing})")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                f += [""] * (len(header) - len(f))
            g = lambda c: f[idx[c]] if c in idx else ""
            cont = g("containment")
            out[g("contig")] = ContigResult(
                g("contig"), g("bin"), int(g("length") or 0), int(g("sampled") or 0),
                int(g("host_hits") or 0), float(cont) if cont else None, g("host"),
                g("call") or "unassessed", g("all_hosts"))
    return out


def bin_summary(results: list[ContigResult]) -> list[dict]:
    by_bin: dict[str, dict] = {}
    for r in results:
        d = by_bin.setdefault(r.bin, {"bin": r.bin, "contigs": 0, "bp": 0, "host_contigs": 0,
                                      "host_bp": 0, "hosts": {}})
        d["contigs"] += 1
        d["bp"] += r.length
        if r.call == "host":
            d["host_contigs"] += 1
            d["host_bp"] += r.length
            d["hosts"][r.host] = d["hosts"].get(r.host, 0) + r.length
    rows = []
    for d in by_bin.values():
        d["host_fraction"] = round(d["host_bp"] / d["bp"], 4) if d["bp"] else 0.0
        d["top_host"] = max(sorted(d["hosts"]), key=d["hosts"].get) if d["hosts"] else ""
        del d["hosts"]
        rows.append(d)
    return rows
