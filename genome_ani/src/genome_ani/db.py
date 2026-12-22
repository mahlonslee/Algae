"""The reference database: one sketch file per genome, and a combined index.

Layout of a database folder::

    catalog.tsv          the genomes chosen for download (python -m genome_ani catalog)
    sketches/<id>.gsk    one sketch per reference genome, at the fine scale (default 200)
    index-<build>.tsv    the indexed genomes, in index order
    index-<build>.u64    all genomes' values thinned to the index scale (default 2000),
                         sorted, as unsigned 64-bit little-endian integers
    index-<build>.u32    the genome number of each value in index-<build>.u64
    index.json           k, scales, counts, when the index was built, and which
                         index-<build> files are current

A rebuild writes new index-<build> files and then replaces index.json in one step,
so a search that starts during a rebuild (for example while fetch adds genomes)
reads either the old index or the new one, never a mix. Old index files are
deleted when nothing has them open (on Windows a mapped file cannot be deleted;
it is removed by a later rebuild).

The index answers "which genomes share this k-mer" with a binary search, so a bin
is compared with every genome at once without loading them. It is memory-mapped,
not read whole. Only the few genomes that share k-mers with a bin are then loaded
at the fine scale for the windowed ANI.
"""

from __future__ import annotations

import csv
import heapq
import json
import mmap
import os
import sys
import time
import uuid
from array import array
from bisect import bisect_left
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from .kmers import Sketch, threshold

DEFAULT_INDEX_SCALED = 2000
GENOME_COLUMNS = ["gid", "id", "organism", "group", "bp", "hashes", "source", "level", "sketch"]
SKETCH_SUFFIX = ".gsk"


def sketch_dir(db: Path) -> Path:
    return Path(db) / "sketches"


def sketch_path(db: Path, gid: str) -> Path:
    return sketch_dir(db) / (safe_name(gid) + SKETCH_SUFFIX)


def safe_name(s: str) -> str:
    """A file name for an id: letters, digits, dot, dash and underscore only."""
    out = "".join(c if c.isalnum() or c in "._-" else "_" for c in s)
    return out or "_"


MISNAMED = Path(__file__).parent / "data" / "misnamed_assemblies.tsv"


@lru_cache(maxsize=None)
def misnamed() -> dict[str, dict]:
    """Accession without its version -> the entry of the packaged list of assemblies NCBI misnames."""
    with open(MISNAMED, newline="", encoding="utf-8") as fh:
        rows = csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        return {r["accession"].split(".")[0]: r for r in rows}


def right_name(acc: str, organism: str) -> dict | None:
    """The entry (organism, taxid, group) to use for an assembly NCBI misnames, else None. Only while
    the name is still NCBI's wrong one: an assembly NCBI has renamed keeps its new name."""
    e = misnamed().get((acc or "").split(".")[0])
    return e if e and (organism or "").startswith(e["ncbi_organism"]) else None


def write_tsv(path: Path, columns: list[str], rows: list[dict]) -> None:
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else str(r.get(k)).replace("\t", " ").replace("\n", " "))
                        for k in columns})
    tmp.replace(path)


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# --------------------------------------------------------------------------- build

def build_index(db: Path, *, index_scaled: int = DEFAULT_INDEX_SCALED, progress=None) -> dict:
    """Merge every sketch under db/sketches into the index. Rebuilds from scratch."""
    db = Path(db)
    files = sorted(sketch_dir(db).glob("*" + SKETCH_SUFFIX))
    if not files:
        raise ValueError(f"no sketches in {sketch_dir(db)}: run fetch or add first")
    lim = threshold(index_scaled)
    genomes, thinned = [], []
    k = scaled = None
    for f in files:
        sk = Sketch.read(f)
        if k is None:
            k, scaled = sk.k, sk.scaled
        if sk.k != k:
            raise ValueError(f"{f}: k={sk.k}, other sketches have k={k}; sketch all genomes the same way")
        if index_scaled < sk.scaled:
            raise ValueError(f"index scale {index_scaled} is finer than {f.name}'s scale {sk.scaled}")
        if sk.scaled != scaled:
            raise ValueError(f"{f}: sketched at 1 in {sk.scaled}, other sketches at 1 in {scaled}; "
                             "sketch all genomes at the same scale (or add again with --replace)")
        vals = array("Q", (v for v in sk.values if (v >> 32) < lim))
        genomes.append({"gid": len(genomes), "id": sk.name, "organism": sk.meta.get("organism", ""),
                        "group": sk.meta.get("group", ""), "bp": sk.meta.get("bp", ""),
                        "hashes": len(sk.values), "source": sk.meta.get("source", ""),
                        "level": sk.meta.get("level", ""), "sketch": f.name, "_scaled": sk.scaled})
        thinned.append(vals)
        if progress:
            progress("read", len(genomes), len(files))
    ids = [g["id"] for g in genomes]
    dup = sorted({i for i in ids if ids.count(i) > 1}) if len(set(ids)) != len(ids) else []
    if dup:
        raise ValueError(f"the same genome id in two sketch files: {dup[:5]}")

    build = time.strftime("%Y%m%d-%H%M%S") + "-" + uuid.uuid4().hex[:8]
    names = {"values": f"index-{build}.u64", "ids": f"index-{build}.u32", "genomes": f"index-{build}.tsv"}
    tmp_v = db / names["values"]
    tmp_i = db / names["ids"]
    total = 0
    t0 = time.time()
    bv, bi = array("Q"), array("I")
    with open(tmp_v, "wb") as fv, open(tmp_i, "wb") as fi:
        def flush():
            if sys.byteorder != "little":
                bv.byteswap()
                bi.byteswap()
            bv.tofile(fv)
            bi.tofile(fi)
            del bv[:]
            del bi[:]
        streams = [_tagged(vals, g) for g, vals in enumerate(thinned)]
        for v, g in heapq.merge(*streams):
            bv.append(v)
            bi.append(g)
            if len(bv) >= 1 << 20:
                total += len(bv)
                flush()
                if progress:
                    progress("merge", total, None)
        total += len(bv)
        flush()
    meta = {"k": k, "scaled": scaled, "index_scaled": index_scaled, "genomes": len(genomes),
            "values": total, "built": time.strftime("%Y-%m-%d %H:%M:%S"),
            "seconds": round(time.time() - t0, 1), "byteorder": "little"}
    for g in genomes:
        g.pop("_scaled", None)
    meta["files"] = names
    write_tsv(db / names["genomes"], GENOME_COLUMNS, genomes)
    tmp = db / "index.json.tmp"
    tmp.write_text(json.dumps(meta, indent=1), encoding="utf-8")
    os.replace(tmp, db / "index.json")      # the switch to the new index
    keep = set(names.values())
    for old in list(db.glob("index-*.u64")) + list(db.glob("index-*.u32")) + list(db.glob("index-*.tsv")) + \
            [db / "index.u64", db / "index.u32", db / "genomes.tsv"]:
        if old.name not in keep and old.exists():
            try:
                old.unlink()
            except OSError:
                pass                         # still open by a search (Windows); next rebuild
    return meta


def _tagged(vals, g):
    for v in vals:
        yield v, g


# --------------------------------------------------------------------------- open

class _Mapped:
    """A read-only memory map of a file of fixed-size integers."""

    def __init__(self, path: Path, fmt: str, size: int, count: int):
        self.fh = open(path, "rb")
        n = os.fstat(self.fh.fileno()).st_size
        if n != size * count:
            self.fh.close()
            raise ValueError(f"{path}: {n} bytes, expected {size * count}; rebuild the index")
        if count == 0:
            self.mm, self.view = None, array(fmt)
        else:
            self.mm = mmap.mmap(self.fh.fileno(), 0, access=mmap.ACCESS_READ)
            self.view = memoryview(self.mm).cast(fmt)

    def close(self):
        if isinstance(self.view, memoryview):
            self.view.release()
        if self.mm is not None:
            self.mm.close()
        self.fh.close()


@dataclass
class Genome:
    gid: int
    id: str
    organism: str
    group: str
    bp: int
    hashes: int
    source: str
    level: str
    sketch: str


class Database:
    """An opened reference database. Use as a context manager, or call close()."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        try:
            self.meta = json.loads((self.path / "index.json").read_text(encoding="utf-8"))
        except OSError:
            raise ValueError(f"{self.path} has no index: run `python -m genome_ani index --db {self.path}`") from None
        if sys.byteorder != "little":
            raise ValueError("this database format needs a little-endian computer")
        files = self.meta.get("files") or {"values": "index.u64", "ids": "index.u32", "genomes": "genomes.tsv"}
        rows = read_tsv(self.path / files["genomes"])
        self.genomes = [Genome(int(r["gid"]), r["id"], r.get("organism", ""), r.get("group", ""),
                               int(float(r.get("bp") or 0)), int(float(r.get("hashes") or 0)),
                               r.get("source", ""), r.get("level", ""), r.get("sketch", ""))
                        for r in rows]
        for g in self.genomes:       # sketches made before an assembly was found to be misnamed
            e = right_name(g.id, g.organism)
            if e:
                g.organism, g.group = e["organism"], e["group"]
        if len(self.genomes) != int(self.meta["genomes"]):
            raise ValueError(f"{self.path}: {files['genomes']} does not match index.json; rebuild the index")
        n = int(self.meta["values"])
        self._v = _Mapped(self.path / files["values"], "Q", 8, n)
        try:
            self._i = _Mapped(self.path / files["ids"], "I", 4, n)
        except Exception:
            self._v.close()
            raise
        self.k = int(self.meta["k"])
        self.scaled = int(self.meta["scaled"])
        self.index_scaled = int(self.meta["index_scaled"])
        self.index_limit = threshold(self.index_scaled)
        self._cache: dict[int, array] = {}

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self) -> None:
        self._cache.clear()
        for m in (getattr(self, "_v", None), getattr(self, "_i", None)):
            if m is not None:
                m.close()

    def __len__(self) -> int:
        return len(self.genomes)

    def lookup(self, value: int) -> list[int]:
        """Genome numbers that hold this value (index scale)."""
        v, ids = self._v.view, self._i.view
        j = bisect_left(v, value)
        out = []
        n = len(v)
        while j < n and v[j] == value:
            out.append(ids[j])
            j += 1
        return out

    def shared_counts(self, values) -> dict[int, int]:
        """Per genome, how many of `values` (index-scale values, distinct) it holds."""
        counts: dict[int, int] = {}
        for x in values:
            for g in self.lookup(x):
                counts[g] = counts.get(g, 0) + 1
        return counts

    def values_of(self, gid: int, cache: int = 16) -> array:
        """A genome's sampled values (sorted array, 8 bytes each), least recently used cached."""
        if gid in self._cache:
            vals = self._cache.pop(gid)
            self._cache[gid] = vals          # most recently used last
            return vals
        g = self.genomes[gid]
        vals = Sketch.read(sketch_dir(self.path) / g.sketch).values
        while len(self._cache) >= cache:
            self._cache.pop(next(iter(self._cache)))
        self._cache[gid] = vals
        return vals
