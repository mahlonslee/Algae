"""k-mer sampling, FASTA reading and genome sketch files.

A k-mer is sampled when the CRC-32 of its canonical form (the smaller of the
k-mer and its reverse complement) is below 2**32 / scaled (FracMinHash), so about
one k-mer in `scaled` is kept and the same k-mer is kept in every genome. Each
kept k-mer is one 64-bit value: the CRC-32 in the top half, so a sketch made at
a fine scale can be thinned to a coarser one, and 32 bits of BLAKE2b in the
bottom half, so two different k-mers almost never share a value. Two- and
three-letter repeats and homopolymers are never kept.

This is the same scheme as host_filter.sketch (the host-genome screen); it is
kept separate so that this package installs and runs on its own.

Pure standard library, so it runs the same on native Windows and Linux.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import json
import re
import sys
import zipfile
import zlib
from array import array
from dataclasses import dataclass, field
from pathlib import Path
from typing import BinaryIO, Iterator

DEFAULT_K = 21
DEFAULT_SCALED = 200
MIN_DISTINCT_TRIMERS = 6       # a 21-mer has 19 three-letter words; simple repeats have 1 to 4
FASTA_SUFFIXES = (".fa", ".fna", ".fasta", ".fas", ".fsa")

_COMP = bytes.maketrans(b"ACGT", b"TGCA")
_ACGT_RUN = re.compile(rb"[ACGT]+")
_UPPER = bytes.maketrans(b"acgtn", b"ACGTN")


def threshold(scaled: int) -> int:
    """Sampled k-mers have CRC-32 below this."""
    if int(scaled) < 1:
        raise ValueError("scaled must be 1 or more")
    return (1 << 32) // int(scaled)


def _complex_enough(kmer: bytes) -> bool:
    return len({kmer[j:j + 3] for j in range(len(kmer) - 2)}) >= MIN_DISTINCT_TRIMERS


def _value(kmer: bytes, crc: int) -> int:
    low = int.from_bytes(hashlib.blake2b(kmer, digest_size=4).digest(), "little")
    return (crc << 32) | low


def hash_run(seq: bytes, k: int, limit: int) -> Iterator[int]:
    """Sampled values for one run of A/C/G/T (no other letters), duplicates included."""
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
    """Sampled values for a sequence; letters other than A/C/G/T split it."""
    if isinstance(seq, str):
        seq = seq.encode("ascii", "replace")
    seq = seq.translate(_UPPER)
    for m in _ACGT_RUN.finditer(seq):
        yield from hash_run(m.group(0), k, limit)


def thin(values, scaled: int) -> list[int]:
    """The values that a sketch at the coarser `scaled` would hold."""
    lim = threshold(scaled)
    return [v for v in values if (v >> 32) < lim]


# --------------------------------------------------------------------------- FASTA

def is_fasta_name(name: str) -> bool:
    n = name.lower()
    if n.endswith(".gz"):
        n = n[:-3]
    return n.endswith(FASTA_SUFFIXES)


def _open_member(path: Path) -> BinaryIO:
    """A FASTA inside an NCBI Datasets zip: the genomic .fna of the package (largest one)."""
    zf = zipfile.ZipFile(path)
    members = [i for i in zf.infolist() if is_fasta_name(i.filename) and not i.is_dir()]
    if not members:
        zf.close()
        raise ValueError(f"{path}: no FASTA file inside the zip")
    best = max(members, key=lambda i: i.file_size)
    raw = zf.open(best)
    inner = gzip.GzipFile(fileobj=raw) if best.filename.lower().endswith(".gz") else raw
    return _ZipMember(inner, (inner, raw, zf))


class _ZipMember(io.BufferedReader):
    """A zip member that closes its zip file too: Windows cannot delete an open file."""

    def __init__(self, inner, closers):
        super().__init__(inner)   # type: ignore[arg-type]
        self._closers = closers

    def close(self):
        try:
            super().close()
        finally:
            for c in self._closers:
                try:
                    c.close()
                except Exception:
                    pass


def open_binary(path: str | Path) -> BinaryIO:
    path = Path(path)
    with open(path, "rb") as fh:
        head = fh.read(4)
    if head[:2] == b"\x1f\x8b":
        return gzip.open(path, "rb")   # type: ignore[return-value]
    if head == b"PK\x03\x04":
        return _open_member(path)
    return open(path, "rb")


def read_fasta(path: str | Path) -> Iterator[tuple[str, bytes]]:
    """(id, sequence) for each record of a FASTA file (plain, gzipped, or in a zip);
    the id is the header's first word."""
    header, parts = None, []
    with open_binary(path) as fh:
        for line in fh:
            if line.startswith(b">"):
                if header is not None:
                    yield header, b"".join(parts)
                words = line[1:].decode("utf-8", "replace").split()
                header, parts = (words[0] if words else ""), []
            else:
                parts.append(line.strip())
    if header is not None:
        yield header, b"".join(parts)


# --------------------------------------------------------------------------- sketch files

MAGIC = b"GENOMEANI-SKETCH1\n"
FORMAT_VERSION = 1


@dataclass
class Sketch:
    """The sampled k-mers of one reference genome, sorted and unique."""

    name: str                     # accession or other unique id
    k: int
    scaled: int
    values: array = field(default_factory=lambda: array("Q"))
    meta: dict = field(default_factory=dict)   # organism, group, bp, source...

    def __len__(self) -> int:
        return len(self.values)

    def write(self, path: str | Path) -> None:
        header = {**{k: v for k, v in self.meta.items()},
                  "format": FORMAT_VERSION, "name": self.name, "k": self.k, "scaled": self.scaled,
                  "hashes": len(self.values)}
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

    @staticmethod
    def read_header(path: str | Path) -> dict:
        path = Path(path)
        with open(path, "rb") as fh:
            if fh.read(len(MAGIC)) != MAGIC:
                raise ValueError(f"{path} is not a genome_ani sketch")
            header = json.loads(fh.readline().decode("utf-8"))
        if header.get("format") != FORMAT_VERSION:
            raise ValueError(f"{path}: sketch format {header.get('format')} is not supported")
        return header

    @classmethod
    def read(cls, path: str | Path) -> "Sketch":
        path = Path(path)
        with open(path, "rb") as fh:
            if fh.read(len(MAGIC)) != MAGIC:
                raise ValueError(f"{path} is not a genome_ani sketch")
            header = json.loads(fh.readline().decode("utf-8"))
            if header.get("format") != FORMAT_VERSION:
                raise ValueError(f"{path}: sketch format {header.get('format')} is not supported")
            n = int(header["hashes"])
            vals = array("Q")
            try:
                vals.fromfile(fh, n)
            except EOFError:
                raise ValueError(f"{path} is truncated: expected {n} hashes") from None
        if sys.byteorder != "little":
            vals.byteswap()
        meta = {k: v for k, v in header.items() if k not in ("format", "name", "k", "scaled", "hashes")}
        return cls(header["name"], int(header["k"]), int(header["scaled"]), vals, meta)


def sketch_fasta(path: str | Path, name: str, *, k: int = DEFAULT_K, scaled: int = DEFAULT_SCALED,
                 meta: dict | None = None) -> Sketch:
    """Sketch one genome (all records of one FASTA, gzipped FASTA or NCBI zip)."""
    if not 11 <= k <= 31:
        raise ValueError("k must be between 11 and 31")
    limit = threshold(scaled)
    found: set[int] = set()
    bp = seqs = 0
    for _, seq in read_fasta(path):
        seqs += 1
        bp += len(seq)
        found.update(hash_sequence(seq, k, limit))
    if bp == 0:
        raise ValueError(f"{path}: no sequence")
    m = dict(meta or {})
    m.update(bp=bp, sequences=seqs)
    return Sketch(name, k, scaled, array("Q", sorted(found)), m)
