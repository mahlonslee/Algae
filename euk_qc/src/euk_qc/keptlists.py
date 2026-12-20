"""Lineage kept lists: grade a bin against what its relatives carry.

A BUSCO set's genes are not all present in every lineage. A set built from few species keeps a
gene when one of them lacks it (rhodophyta_odb12.2: 7 species, 534 of 1,556 genes miss one of
them), and lineages far from the training species have lost or diverged others. So a finished
genome of such a lineage cannot reach 100%: Cyanidiophyceae score 85 to 95%, Bangiales 66 to 70%
on rhodophyta_odb12.2. The relative completeness counts only the set's genes that are complete
in every finished reference genome of the bin's clade. Finished genomes then score 98 to 100%,
and on simulated partial bins it tracks the true share of the genome within 1 to 2 points
(research/completeness-ceiling in the project).

A kept list is a text file: comment lines, then one BUSCO id per line.

    # clade: Cyanidiophyceae
    # rank: class
    # set: rhodophyta_odb12.2
    # grader: bm-scg-m4
    # refs: GCA_059725245.1,GCA_059727745.1,...
    1000
    ...

`clade` is matched against the bin's dominant clade names, `set` against the marker table's set
(exactly: gene ids differ between odb12 and odb12.2), `grader` against the tool that made the
table (bm-scg-m4 for scan-markers, compleasm; a list without it fits any), and `refs` counts the
reference genomes.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
import re
from pathlib import Path

from .taxonomy import RANKS

DEFAULT_DIR = Path(__file__).parent / "data" / "kept_lists"


@dataclass(frozen=True)
class KeptList:
    clade: str
    rank: str
    marker_set: str
    refs: tuple
    markers: frozenset          # BUSCO ids without the "at<taxid>" suffix (scan-markers writes 1000,
                                # compleasm 1000at2763); the set name is matched exactly, so the number is enough
    grader: str = ""            # the tool whose calls built the list; "" = any
    path: str = field(default="", compare=False)

    @property
    def name(self) -> str:
        return f"{self.clade}.{self.marker_set}" + (f".{self.grader}" if self.grader else "")

    def depth(self) -> int:
        return RANKS.index(self.rank) if self.rank in RANKS else -1


def read_kept_list(path: Path) -> KeptList:
    meta, ids = {}, []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                key, sep, val = line.lstrip("#").partition(":")
                if sep:
                    meta[key.strip().lower()] = val.strip()
                continue
            ids.append(line.split()[0])
    for key in ("clade", "set"):
        if not meta.get(key):
            raise ValueError(f"{path}: kept list has no '# {key}:' line")
    refs = tuple(r.strip() for r in meta.get("refs", "").split(",") if r.strip())
    return KeptList(meta["clade"], meta.get("rank", "").lower(), meta["set"].lower(), refs,
                    frozenset(bare_busco_id(i) for i in ids), meta.get("grader", "").lower(), str(path))


def bare_busco_id(marker: str) -> str:
    """1000at2763 -> 1000."""
    return re.sub(r"at\d+$", "", marker)


@lru_cache(maxsize=8)
def load_kept_lists(folder: str = "") -> tuple:
    """Every kept list in folder (default: the packaged ones). A missing folder gives none."""
    root = Path(folder) if folder else DEFAULT_DIR
    if not root.is_dir():
        return ()
    return tuple(read_kept_list(p) for p in sorted(root.glob("*.txt")))


def pick_kept_list(lists, marker_set: str, clades, min_refs: int, grader: str = ""):
    """-> (list to use, calibrated). Among the lists made for this marker set and this grader
    (a list that names no grader fits any) whose clade is one of the bin's dominant clades, the
    deepest with at least min_refs references; if none has enough, the deepest of the others,
    uncalibrated. (None, False) when no list fits.

    The grader matters: on the same finished Galdieria genomes the bm-scg-m4 scanner finds 300 to
    460 fewer genes than compleasm, so a list built from compleasm calls reads 64 to 81% on the
    scanner's tables of whole genomes."""
    ms = (marker_set or "").strip().lower()
    gr = (grader or "").strip().lower()
    fits = [k for k in lists if k.marker_set == ms and k.clade in clades and k.grader in ("", gr)]
    if not fits:
        return None, False
    fits.sort(key=lambda k: (-k.depth(), -len(k.refs), k.clade))
    good = [k for k in fits if len(k.refs) >= min_refs]
    if good:
        return good[0], True
    return fits[0], False
