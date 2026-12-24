"""Host-genome sketches: a FracMinHash sample of a host reference genome's k-mers.

A k-mer is kept when the CRC-32 of its canonical form (the smaller of the k-mer
and its reverse complement) is below 2**32 / scaled, so about one k-mer in
`scaled` is kept, and the same k-mer is kept in every sequence. Each kept k-mer
is stored as one 64-bit value: the CRC-32 in the top half (so a sketch made at a
finer scale can be thinned to a coarser one) and 32 bits of BLAKE2b in the
bottom half (so two different k-mers almost never share a value).

Low-complexity k-mers (two- and three-base repeats, homopolymers) are never kept,
because microsatellites are shared by unrelated genomes.

Pure standard library, so it runs the same on native Windows and Linux.
Building is parallel across processes; on Windows the caller must sit under an
`if __name__ == "__main__":` guard (the command line does).
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
import sys
import time
import zlib
from array import array
from dataclasses import dataclass, field
from pathlib import Path
from typing import BinaryIO, Iterator

MAGIC = b"HOSTSKETCH1\n"
FORMAT_VERSION = 1
DEFAULT_K = 21
DEFAULT_SCALED = 100
MIN_DISTINCT_TRIMERS = 6       # a 21-mer has 19 three-letter words; repeats have 1 to 4

_COMP = bytes.maketrans(b"ACGT", b"TGCA")
_ACGT_RUN = re.compile(rb"[ACGT]+")
_UPPER = bytes.maketrans(b"acgtn", b"ACGTN")
CHUNK_BP = 4_000_000


def pool_size(threads: int) -> int:
    """Windows' multiprocessing pool waits on at most 63 handles: stay under it."""
    threads = max(1, int(threads))
    return min(threads, 60) if sys.platform == "win32" else threads


def threshold(scaled: int) -> int:
    """Kept k-mers have CRC-32 below this."""
    if scaled < 1:
        raise ValueError("scaled must be 1 or more")
    return (1 << 32) // int(scaled)


def _complex_enough(kmer: bytes) -> bool:
    return len({kmer[j:j + 3] for j in range(len(kmer) - 2)}) >= MIN_DISTINCT_TRIMERS


def _value(kmer: bytes, crc: int) -> int:
    low = int.from_bytes(hashlib.blake2b(kmer, digest_size=4).digest(), "little")
    return (crc << 32) | low


def hash_run(seq: bytes, k: int, limit: int) -> Iterator[int]:
    """Kept values for one run of A/C/G/T (no other letters), duplicates included."""
    n = len(seq)
    if n < k:
        return
    rc = seq.translate(_COMP)[::-1]
    crc = zlib.crc32
    for i in range(n - k + 1):
        f = seq[i:i + k]
        r = rc[n - i - k:n - i]
        c = f if f <= r else r
        h = crc(c)
        if h < limit and _complex_enough(c):
            yield _value(c, h)


def hash_sequence(seq: bytes | str, k: int, limit: int) -> Iterator[int]:
    """Kept values for a sequence; letters other than A/C/G/T split it."""
    if isinstance(seq, str):
        seq = seq.encode("ascii", "replace")
    seq = seq.translate(_UPPER)
    for m in _ACGT_RUN.finditer(seq):
        yield from hash_run(m.group(0), k, limit)


def _hash_chunk(task) -> list[int]:
    seq, k, limit = task
    return list(set(hash_sequence(seq, k, limit)))


# --------------------------------------------------------------------------- FASTA

def open_binary(path: str | Path) -> BinaryIO:
    path = Path(path)
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rb") if gz else open(path, "rb")


def read_fasta_records(path: str | Path) -> Iterator[tuple[str, bytes, bytes]]:
    """(id, full header line without '>', sequence) for each record; id is the
    header's first word."""
    header, parts = None, []
    with open_binary(path) as fh:
        for line in fh:
            if line.startswith(b">"):
                if header is not None:
                    yield _first_word(header), header, b"".join(parts)
                header, parts = line[1:].rstrip(b"\r\n"), []
            else:
                parts.append(line.strip())
    if header is not None:
        yield _first_word(header), header, b"".join(parts)


def _first_word(header: bytes) -> str:
    words = header.decode("utf-8", "replace").split()
    return words[0] if words else ""


def read_fasta_bytes(path: str | Path) -> Iterator[tuple[str, bytes]]:
    """(id, sequence) for each record."""
    for sid, _, seq in read_fasta_records(path):
        yield sid, seq


# --------------------------------------------------------------------------- sketch

@dataclass
class Sketch:
    name: str
    k: int
    scaled: int
    values: array = field(default_factory=lambda: array("Q"))   # sorted, unique
    meta: dict = field(default_factory=dict)

    @property
    def limit(self) -> int:
        return threshold(self.scaled)

    def __len__(self) -> int:
        return len(self.values)

    def write(self, path: str | Path) -> None:
        header = {"format": FORMAT_VERSION, "name": self.name, "k": self.k, "scaled": self.scaled,
                  "hashes": len(self.values), **{k: v for k, v in self.meta.items()
                                                 if k not in ("format", "name", "k", "scaled", "hashes")}}
        vals = self.values
        if sys.byteorder != "little":
            vals = array("Q", vals)
            vals.byteswap()
        path = Path(path)
        tmp = path.with_name(path.name + ".tmp")
        with open(tmp, "wb") as fh:
            fh.write(MAGIC)
            fh.write(json.dumps(header, sort_keys=True).encode("utf-8") + b"\n")
            vals.tofile(fh)
        tmp.replace(path)

    @classmethod
    def read(cls, path: str | Path) -> "Sketch":
        path = Path(path)
        with open(path, "rb") as fh:
            if fh.read(len(MAGIC)) != MAGIC:
                raise ValueError(f"{path} is not a host sketch (make one with: host_filter build)")
            header = json.loads(fh.readline().decode("utf-8"))
            if header.get("format") != FORMAT_VERSION:
                raise ValueError(f"{path}: sketch format {header.get('format')} is not supported")
            vals = array("Q")
            n = int(header["hashes"])
            try:
                vals.fromfile(fh, n)
            except EOFError:
                raise ValueError(f"{path} is truncated: expected {n} hashes") from None
        if sys.byteorder != "little":
            vals.byteswap()
        meta = {k: v for k, v in header.items() if k not in ("name", "k", "scaled", "hashes", "format")}
        return cls(header["name"], int(header["k"]), int(header["scaled"]), vals, meta)


def build(paths, name: str, *, k: int = DEFAULT_K, scaled: int = DEFAULT_SCALED,
          threads: int = 1, exclude=None, progress=None, subtract=()) -> Sketch:
    """Sketch the host reference FASTA files in `paths`.

    `exclude` is an optional collection of sequence ids to leave out (for
    example contigs of a coral assembly that are really its algal symbiont).
    When it is not empty, meta records how many of its ids named no sequence
    of the reference ("exclude_not_found") and the first few of them.

    `subtract` is an optional list of algal sketches whose k-mers are left out: a plant's 18S
    shares 40 to 55% of its sampled k-mers with a green alga's, enough to call the alga's own
    rRNA contig host."""
    if not 11 <= k <= 31:
        raise ValueError("k must be between 11 and 31")
    limit = threshold(scaled)
    for s in subtract:
        if s.k != k or s.limit < limit:
            raise ValueError(f"cannot subtract {s.name}: it needs k = {k} and scaled {scaled} or finer")
    stats = {"sequences": 0, "bp": 0}
    paths = [Path(p) for p in paths]
    exclude = set(exclude or ())
    excluded = {"sequences": 0, "bp": 0}
    matched: set = set()

    def tasks():
        for p in paths:
            for sid, seq in read_fasta_bytes(p):
                if sid in exclude:
                    matched.add(sid)
                    excluded["sequences"] += 1
                    excluded["bp"] += len(seq)
                    continue
                stats["sequences"] += 1
                stats["bp"] += len(seq)
                for start in range(0, max(len(seq) - k + 1, 1), CHUNK_BP):
                    yield seq[start:start + CHUNK_BP + k - 1], k, limit

    t0 = time.time()
    found: set[int] = set()
    threads = pool_size(threads)
    if threads > 1:
        # Submit a few chunks per worker at a time: Pool.imap would read the
        # whole genome into its task queue at once.
        import multiprocessing as mp
        from itertools import islice
        it = tasks()
        with mp.get_context("spawn").Pool(threads) as pool:
            while True:
                batch = list(islice(it, threads * 2))
                if not batch:
                    break
                for part in pool.imap_unordered(_hash_chunk, batch):
                    found.update(part)
                if progress:
                    progress(stats["bp"], len(found))
    else:
        for task in tasks():
            found.update(_hash_chunk(task))
            if progress:
                progress(stats["bp"], len(found))
    before = len(found)
    for s in subtract:
        found.difference_update(s.values)
    values = array("Q", sorted(found))
    meta = {"sources": [str(p) for p in paths], "sequences": stats["sequences"], "bp": stats["bp"],
            "excluded_sequences": excluded["sequences"], "excluded_bp": excluded["bp"],
            "seconds": round(time.time() - t0, 1), "created": time.strftime("%Y-%m-%d %H:%M:%S")}
    if subtract:
        meta["subtracted"] = [s.name for s in subtract]
        meta["subtracted_hashes"] = before - len(found)
    if exclude:
        missing = sorted(exclude - matched)
        meta["exclude_ids"] = len(exclude)
        meta["exclude_not_found"] = len(missing)
        meta["exclude_not_found_examples"] = missing[:5]
    return Sketch(name, k, scaled, values, meta)
