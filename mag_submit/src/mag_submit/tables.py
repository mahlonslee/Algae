"""Small TSV helpers (standard library only)."""

from __future__ import annotations

import csv
import io
import os
from pathlib import Path


def read_tsv(path: str | Path) -> list[dict]:
    """Rows of a tab-separated file with a header; [] when the file does not exist.
    Reads a UTF-8 byte-order mark (Excel) transparently; lines starting with '#' after the
    header are skipped (ENA's '#units' row)."""
    path = Path(path)
    if not path.is_file():
        return []
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    out = []
    for r in rows:
        first = next(iter(r.values()), "") or ""
        if first.startswith("#"):
            continue
        out.append({(k or "").strip(): (v or "").strip() if isinstance(v, str) else "" for k, v in r.items()})
    return out


def tsv_text(columns: list[str], rows: list[dict]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore",
                       quoting=csv.QUOTE_MINIMAL)
    w.writeheader()
    for row in rows:
        w.writerow({k: _cell(row.get(k)) for k in columns})
    return buf.getvalue()


def _cell(v) -> str:
    if v is None:
        return ""
    if isinstance(v, bool):
        return "yes" if v else ""
    if isinstance(v, float):
        return f"{v:.2f}".rstrip("0").rstrip(".") if v == v else ""
    return str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def write_text(path: str | Path, text: str) -> None:
    """Write atomically (temporary file, then rename), with Unix line ends."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    os.replace(tmp, path)


def write_tsv(path: str | Path, columns: list[str], rows: list[dict]) -> None:
    write_text(path, tsv_text(columns, rows))
