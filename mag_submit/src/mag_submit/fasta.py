"""Read a MAG's FASTA files, clean them to the archives' rules and write the submission copies.

Rules applied (NCBI genome and WGS FAQ, ENA assembly validation):
- only IUPAC nucleotide letters; anything else (digits, '-', '*', '.') fails the file
- no sequence shorter than 200 bp (NCBI; ENA's own floor is 20 bp): dropped and counted
- no leading or trailing Ns: trimmed (both archives reject them)
- a sequence that is all N, or under 200 bp once trimmed, is dropped
- sequence names unique and short: every contig is renamed <isolate>_<n> (NCBI allows 50 characters),
  and the old names go into contig_map.tsv
"""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass, field
from pathlib import Path

IUPAC = set("ACGTRYSWKMBDHVN")
_CIRCULAR = (
    re.compile(r"(?:^|[\s;])(?:circular|suggestCircular|is_circular)=(?:true|yes|y|1)\b", re.I),
    re.compile(r"(?:^|\s)circular(?:\s|$)", re.I),
)
# the assembly solver names a closed circle <bin>_c<j>_len<N>_circ, with no tag; euk_qc keeps that name
_CIRC_SUFFIX = re.compile(r"_circ$", re.I)
_TERMINAL_N = re.compile(r"^N+|N+$")


@dataclass
class Contig:
    id: str
    header: str
    seq: str
    location: str = ""        # "", "chloroplast" or "mitochondrion"
    source: str = ""          # file it came from

    @property
    def circular(self) -> bool:
        return any(p.search(self.header) for p in _CIRCULAR) or bool(_CIRC_SUFFIX.search(self.id))


def open_text(path: str | Path):
    path = Path(path)
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def read_fasta(path: str | Path, location: str = "") -> list[Contig]:
    out: list[Contig] = []
    header, chunks = None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    out.append(_contig(header, chunks, location, path))
                header, chunks = line[1:].strip(), []
            elif header is not None:
                chunks.append(line.strip())
            elif line.strip():
                raise ValueError(f"{path}: sequence before the first '>' header")
    if header is not None:
        out.append(_contig(header, chunks, location, path))
    return out


def _contig(header: str, chunks: list[str], location: str, path) -> Contig:
    cid = header.split()[0] if header.split() else ""
    return Contig(cid, header, "".join(chunks).upper(), location, Path(path).name)


@dataclass
class CleanResult:
    contigs: list[Contig] = field(default_factory=list)       # kept, in order, trimmed
    problems: list[str] = field(default_factory=list)          # fatal: the MAG cannot be submitted as is
    dropped_short: int = 0
    dropped_short_bp: int = 0
    dropped_all_n: int = 0
    trimmed: int = 0
    trimmed_bp: int = 0
    duplicate_ids: int = 0
    duplicate_seqs: int = 0

    @property
    def bp(self) -> int:
        return sum(len(c.seq) for c in self.contigs)

    def bp_of(self, location: str) -> int:
        return sum(len(c.seq) for c in self.contigs if c.location == location)

    @property
    def n_fraction(self) -> float:
        bp = self.bp
        return sum(c.seq.count("N") for c in self.contigs) / bp if bp else 0.0

    @property
    def gc(self) -> float:
        acgt = sum(len(c.seq) - c.seq.count("N") for c in self.contigs)
        gc = sum(c.seq.count("G") + c.seq.count("C") + c.seq.count("S") for c in self.contigs)
        return 100.0 * gc / acgt if acgt else 0.0

    def n50(self, location: str = "") -> int:
        lens = sorted((len(c.seq) for c in self.contigs if c.location == location), reverse=True)
        half, run = sum(lens) / 2, 0
        for n in lens:
            run += n
            if run >= half:
                return n
        return 0


def clean(contigs: list[Contig], min_len: int = 200) -> CleanResult:
    res = CleanResult()
    seen_ids: set[str] = set()
    seen_seqs: set[str] = set()
    for c in contigs:
        bad = set(c.seq) - IUPAC
        if bad:
            res.problems.append(f"{c.source}: contig {c.id} has characters that are not IUPAC nucleotides: "
                                + "".join(sorted(bad))[:20])
            continue
        if c.id in seen_ids:
            res.duplicate_ids += 1
        seen_ids.add(c.id)
        seq = c.seq
        if _TERMINAL_N.search(seq):
            t = _TERMINAL_N.sub("", seq)
            if not t:
                res.dropped_all_n += 1
                continue
            res.trimmed += 1
            res.trimmed_bp += len(seq) - len(t)
            seq = t
        if len(seq) < min_len:
            res.dropped_short += 1
            res.dropped_short_bp += len(seq)
            continue
        if seq in seen_seqs:
            res.duplicate_seqs += 1
        seen_seqs.add(seq)
        res.contigs.append(Contig(c.id, c.header, seq, c.location, c.source))
    return res


def ncbi_location(location: str) -> str:
    """FASTA modifier value for an organelle contig."""
    return {"chloroplast": "chloroplast", "mitochondrion": "mitochondrion"}.get(location, "")


def renamed(res: CleanResult, isolate: str) -> list[tuple[str, Contig]]:
    """New names: nuclear contigs first (longest first), then plastid, then mitochondrion."""
    order = {"": 0, "chloroplast": 1, "mitochondrion": 2}
    cs = sorted(res.contigs, key=lambda c: (order.get(c.location, 3), -len(c.seq), c.id))
    width = max(5, len(str(len(cs))))
    return [(f"{isolate}_{i:0{width}d}", c) for i, c in enumerate(cs, 1)]


def _wrap(seq: str, width: int = 80):
    for i in range(0, len(seq), width):
        yield seq[i:i + width] + "\n"


def write_ncbi(path: Path, named: list[tuple[str, Contig]], runs: list[str]) -> None:
    """NCBI: plain FASTA, SRA run accessions in each header ([SRA=...], as the WGS FAQ asks for MAGs),
    organelle contigs with [location=...] and a single-contig circular organelle with [topology=circular]."""
    path.parent.mkdir(parents=True, exist_ok=True)
    sra = f" [SRA={','.join(runs)}]" if runs else ""
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", encoding="ascii", newline="\n") as fh:
        for name, c in named:
            mods = sra
            loc = ncbi_location(c.location)
            if loc:
                mods += f" [location={loc}]"
                if c.circular:
                    mods += " [topology=circular] [completeness=complete]"
            fh.write(f">{name}{mods}\n")
            fh.writelines(_wrap(c.seq))
    tmp.replace(path)


def write_ena(path: Path, named: list[tuple[str, Contig]]) -> None:
    """ENA: gzipped FASTA, plain names (Webin-CLI takes organelles from the chromosome list)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with gzip.open(tmp, "wt", encoding="ascii", newline="\n", compresslevel=6) as fh:
        for name, c in named:
            fh.write(f">{name}\n")
            fh.writelines(_wrap(c.seq))
    tmp.replace(path)
