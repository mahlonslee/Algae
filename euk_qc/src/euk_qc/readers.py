"""Readers for the files the check consumes. All accept plain or .gz paths."""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator, TextIO


def open_text(path: str | Path) -> TextIO:
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline=None)
    return open(path, "r", encoding="utf-8", newline=None)


def first_word(text: str) -> str:
    return text.split()[0] if text.strip() else ""


# --------------------------------------------------------------------------- FASTA

@dataclass
class Contig:
    id: str
    header: str
    seq: str
    depth: float | None = None
    circular: bool = False

    @property
    def length(self) -> int:
        return len(self.seq)


_DEPTH_PATTERNS = [
    re.compile(r"(?:^|[\s;])(?:cov|depth|coverage|multi|mean_cov)=([0-9.eE+-]+)"),
    re.compile(r"_cov_([0-9.eE+-]+)"),          # SPAdes
]
_CIRCULAR_PATTERNS = [
    re.compile(r"(?:^|[\s;])(?:circular|suggestCircular|is_circular)=(?:true|yes|y|1)\b", re.I),
    re.compile(r"(?:^|\s)circular(?:\s|$)", re.I),
    # opus_onephase names closed circles {bin}_c{j}_len{N}_circ[_...]
    re.compile(r"_circ(?:_|\s|$)"),
]


def parse_header(header: str) -> tuple[float | None, bool]:
    depth = None
    for pat in _DEPTH_PATTERNS:
        m = pat.search(header)
        if m:
            try:
                depth = float(m.group(1))
            except ValueError:
                depth = None
            break
    circular = any(p.search(header) for p in _CIRCULAR_PATTERNS)
    return depth, circular


def read_fasta(path: str | Path) -> Iterator[Contig]:
    header = None
    chunks: list[str] = []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    yield _make_contig(header, chunks)
                header = line[1:]
                chunks = []
            elif line:
                chunks.append(line.strip())
    if header is not None:
        yield _make_contig(header, chunks)


def _make_contig(header: str, chunks: list[str]) -> Contig:
    depth, circular = parse_header(header)
    return Contig(first_word(header), header, "".join(chunks), depth, circular)


def write_fasta(path: str | Path, contigs, width: int = 80) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        for c in contigs:
            out.write(f">{c.header}\n")
            for i in range(0, len(c.seq), width):
                out.write(c.seq[i:i + width] + "\n")


# --------------------------------------------------------------------------- simple tables

def _rows(path: str | Path) -> Iterator[list[str]]:
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if not line or line.startswith("#"):
                continue
            yield line.split("\t")


def read_depth_table(path: str | Path) -> dict[str, float]:
    """contig <tab> depth. A header row and extra columns are tolerated
    (MetaBAT2's jgi depth file works: its third column is the total depth)."""
    out: dict[str, float] = {}
    col = 1
    for i, row in enumerate(_rows(path)):
        if i == 0 and row[0] in ("contigName", "contig", "contig_id", "sequence_id"):
            if "totalAvgDepth" in row:
                col = row.index("totalAvgDepth")
            continue
        try:
            out[first_word(row[0])] = float(row[col])
        except (IndexError, ValueError):
            continue
    return out


def read_id_list(path: str | Path) -> set[str]:
    return {first_word(r[0]) for r in _rows(path) if r and r[0].strip()}


# --------------------------------------------------------------------------- host screen

@dataclass
class HostKmerHit:
    host: str           # name of the host sketch with the highest containment
    sampled: int        # the contig's sampled k-mers at that sketch's scale
    hits: int           # of those, how many are in the host genome
    containment: float


def read_host_screen(path: str | Path) -> dict[str, HostKmerHit]:
    """host_filter screen's per-contig TSV (contig, ..., sampled, host_hits,
    containment, host, ...). Contigs with no host k-mer are left out."""
    out: dict[str, HostKmerHit] = {}
    header = None
    for row in _rows(path):
        if header is None:
            header = {c.strip(): i for i, c in enumerate(row)}
            missing = [c for c in ("contig", "sampled", "host_hits", "containment", "host") if c not in header]
            if missing:
                raise ValueError(f"{path}: not a host_filter screen table (missing columns {missing})")
            continue
        get = lambda c: row[header[c]].strip() if header[c] < len(row) else ""
        hits = _int(get("host_hits"))
        if hits <= 0 or not get("containment"):
            continue
        sampled = _int(get("sampled"))
        # the TSV rounds containment to 4 decimals; recompute it from the integer counts so a
        # contig just under the threshold is not called host here and clean by host_filter
        containment = hits / sampled if sampled > 0 else float(get("containment"))
        out[first_word(get("contig"))] = HostKmerHit(get("host") or "host", sampled, hits, containment)
    return out


# --------------------------------------------------------------------------- Tiara

@dataclass
class TiaraCall:
    first: str      # archaea, bacteria, prokarya, eukarya, organelle, unknown
    second: str     # plastid, mitochondrion, unknown, n/a


def read_tiara(path: str | Path) -> dict[str, TiaraCall]:
    """Tiara's out.txt: sequence_id, class_fst_stage, class_snd_stage[, probabilities]."""
    out: dict[str, TiaraCall] = {}
    for row in _rows(path):
        if row[0] == "sequence_id":
            continue
        if len(row) < 2:
            continue
        second = row[2].strip().lower() if len(row) > 2 else "n/a"
        out[first_word(row[0])] = TiaraCall(row[1].strip().lower(), second)
    return out


# --------------------------------------------------------------------------- rRNA

_RRNA_NAMES = {
    "18s": "18S", "ssu": "18S", "28s": "28S", "25s": "28S", "lsu": "28S",
    "5_8s": "5.8S", "5.8s": "5.8S", "5s": "5S", "16s": "16S", "23s": "23S", "12s": "12S",
}


def _rrna_type(text: str) -> str | None:
    t = text.lower().replace(" ", "_")
    for key in ("5_8s", "5.8s", "18s", "28s", "25s", "16s", "23s", "12s", "5s", "ssu", "lsu"):
        if re.search(rf"(?:^|[^0-9a-z.]){re.escape(key)}(?:[^0-9a-z]|$)", t):
            return _RRNA_NAMES[key]
    return None


def read_rrna(path: str | Path) -> dict[str, set[str]]:
    """Barrnap GFF3 (Name=18S_rRNA), a two-column TSV (contig, type), or scan-rrna's
    rrna.tsv, of which only the rows with counted=True are read."""
    out: dict[str, set[str]] = {}
    counted_col = None
    for row in _rows(path):
        if row and row[0].lower() in ("contig", "sequence_id", "seqid"):
            low = [c.strip().lower() for c in row]
            counted_col = low.index("counted") if "counted" in low else None
            continue
        if counted_col is not None:    # scan-rrna: decoys and weak partial hits are listed too
            if len(row) <= counted_col or row[counted_col].strip() != "True":
                continue
            kind = _rrna_type(row[1])
        elif len(row) >= 9:            # GFF3
            m = re.search(r"(?:Name|product)=([^;]+)", row[8])
            kind = _rrna_type(m.group(1) if m else row[8])
        elif len(row) >= 2:
            kind = _rrna_type(row[1])
        else:
            continue
        if kind:
            out.setdefault(first_word(row[0]), set()).add(kind)
    return out


# --------------------------------------------------------------------------- markers

@dataclass
class MarkerHit:
    marker: str
    contig: str
    start: int
    end: int
    complete: bool          # False for fragmented / interspaced hits


@dataclass
class MarkerTable:
    markers: set[str] = field(default_factory=set)      # every marker of the set, incl. missing
    hits: list[MarkerHit] = field(default_factory=list)
    source: str = ""
    lineage: str = ""      # the BUSCO set the table was made with, when its header names it
    grader: str = ""       # what made it: "bm-scg-m4" (scan-markers), "compleasm" or "busco"; "" unknown


_COMPLETE = {"complete", "single", "duplicated"}
# Headers that name the lineage set: BUSCO and compleasm ("# The lineage dataset is: X (..."),
# compleasm ("## lineage: X") and euk_qc scan-markers ("..., lineage X, N markers").
_LINEAGE_HEADER = re.compile(r"lineage dataset is:\s*(\S+)|^##\s*lineage:\s*(\S+)|\blineage\s+([^\s,]+),", re.I)
_FRAGMENT = {"fragmented", "interspaced", "interspersed", "incomplete"}


def read_busco_table(path: str | Path) -> MarkerTable:
    """BUSCO 5/6 full_table.tsv, compleasm full_table.tsv, or compleasm
    full_table_busco_format.tsv. Retrocopy and Missing rows add the marker to
    the set without a hit."""
    table = MarkerTable(source=str(path))
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("#") and not table.lineage:
                m = _LINEAGE_HEADER.search(line)
                if m:
                    table.lineage = next(g for g in m.groups() if g)
            if not table.grader:
                table.grader = _grader(line)
            if not line or line.startswith("#") or line.startswith("Gene\tStatus"):
                continue
            row = line.split("\t")
            marker, status = row[0], (row[1].strip().lower() if len(row) > 1 else "missing")
            table.markers.add(marker)
            if status not in _COMPLETE and status not in _FRAGMENT:
                continue
            if len(row) < 3 or not row[2]:
                continue
            start = _int(row[3]) if len(row) > 3 else 0
            end = _int(row[4]) if len(row) > 4 else 0
            table.hits.append(MarkerHit(marker, first_word(row[2]), start, end, status in _COMPLETE))
    if not table.lineage:
        table.lineage = _lineage_beside(Path(path))
    return table


def _lineage_beside(path: Path) -> str:
    """The set of a table that does not name it. compleasm 0.2.10 writes <out>/<set>/full_table.tsv
    with bare column names, and names the set in the full_table_busco_format.tsv beside it and in
    the folder name."""
    twin = path.with_name("full_table_busco_format.tsv")
    if path.name == "full_table.tsv" and twin.is_file():
        with open_text(twin) as fh:
            for line in fh:
                if not line.startswith("#"):
                    break
                m = _LINEAGE_HEADER.search(line)
                if m:
                    return next(g for g in m.groups() if g)
    folder = path.parent.name
    return folder if re.fullmatch(r"[a-z0-9_-]+_odb\d+(?:\.\d+)?", folder) else ""


def _grader(line: str) -> str:
    """The tool a marker table's header or column line names, or ""."""
    low = line.lower()
    if line.startswith("#") and "scan-markers" in low:
        return "bm-scg-m4" if "bm-scg" in low else "scan-markers"
    if line.startswith("#") and "compleasm" in low:
        return "compleasm"
    if line.startswith("#") and "busco version" in low:
        return "busco"
    if line.startswith("Gene\tStatus") and "best gene" in low:   # compleasm full_table.tsv columns
        return "compleasm"
    return ""


def read_generic_markers(path: str | Path, marker_list: set[str] | None = None) -> MarkerTable:
    """Generic hit table from any scanner (for example bm-scg-m4 or pyhmmer):
    marker <tab> contig [<tab> start <tab> end]. Every row is a complete hit.
    The full marker set comes from marker_list; without it only markers with a
    hit are known, so completeness cannot be computed."""
    table = MarkerTable(source=str(path))
    for row in _rows(path):
        if len(row) < 2 or row[0].lower() in ("marker", "busco_id", "profile"):
            continue
        start = _int(row[2]) if len(row) > 2 else 0
        end = _int(row[3]) if len(row) > 3 else 0
        table.hits.append(MarkerHit(row[0], first_word(row[1]), start, end, True))
        table.markers.add(row[0])
    if marker_list is not None:
        table.markers = set(marker_list)
        table.hits = [h for h in table.hits if h.marker in table.markers]
    return table


def _int(text: str) -> int:
    try:
        return int(float(text))
    except ValueError:
        return 0


# --------------------------------------------------------------------------- EukCC

_FASTA_EXT = re.compile(r"\.(fa|fna|fasta|fas|fsa)(\.gz)?$", re.IGNORECASE)


def _na(text: str):
    t = (text or "").strip()
    if not t or t.upper() == "NA":
        return None
    try:
        return float(t)
    except ValueError:
        return None


def read_eukcc(path: str | Path) -> dict[str, dict]:
    """EukCC 2 results: `eukcc folder` writes eukcc.tsv and bad_quality.tsv with columns
    bin, completeness, contamination, ncbi_lng, ncbi_lng_names; `eukcc single` writes the
    same with `fasta` for `bin`. Keyed by bin name (file name without the FASTA suffix).
    Rows from bad_quality.tsv carry bad_quality=True (EukCC: the chosen marker set is
    supported by less than half of the alignments)."""
    out: dict[str, dict] = {}
    bad = Path(path).name.lower().startswith("bad_quality")
    with open_text(path) as fh:
        header = None
        for line in fh:
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            row = line.split("\t")
            if header is None:
                header = [h.strip().lower() for h in row]
                if "completeness" not in header:
                    raise ValueError(f"{path}: not a EukCC table (no completeness column)")
                continue
            rec = dict(zip(header, row))
            name = Path((rec.get("bin") or rec.get("fasta") or "").strip()).name
            if not name:
                continue
            name = _FASTA_EXT.sub("", name)
            out[name] = {
                "completeness": _na(rec.get("completeness", "")),
                "contamination": _na(rec.get("contamination", "")),
                "lineage": (rec.get("ncbi_lng_names") or "").strip() if (rec.get("ncbi_lng_names") or "").strip() != "NA" else "",
                "bad_quality": bad,
                "source": str(path),
            }
    return out
