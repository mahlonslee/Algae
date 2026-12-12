"""Small FASTA and sequence helpers with no third-party dependencies.

Reads plain or gzip-compressed FASTA, writes FASTA with Unix newlines on every
platform, reverse-complements DNA and translates codons (genetic code 11, the
bacterial and plastid code, which is also correct for standard nuclear genes
apart from the start-codon set).
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Iterable, Iterator, TextIO

_COMP = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")

_BASES = "TCAG"
_AA11 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE_11 = {
    a + b + c: _AA11[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}


def _open_text(path: Path | str) -> TextIO:
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def read_fasta(path: Path | str) -> Iterator[tuple[str, str]]:
    """Yield (header, sequence) pairs. The header excludes the '>'."""
    header: str | None = None
    chunks: list[str] = []
    with _open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            elif header is not None:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def write_fasta(path: Path | str, records: Iterable[tuple[str, str]], width: int = 80) -> int:
    """Write records; returns how many were written. Always uses '\\n'."""
    n = 0
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for header, seq in records:
            fh.write(f">{header}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")
            n += 1
    return n


def seq_id(header: str) -> str:
    """The first whitespace-delimited word of a header, as BLAST reports it."""
    return header.split()[0] if header else header


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def translate(seq: str, table: dict[str, str] = CODON_TABLE_11) -> str:
    seq = seq.upper().replace("U", "T")
    out = []
    for i in range(0, len(seq) - 2, 3):
        out.append(table.get(seq[i : i + 3], "X"))
    return "".join(out)
