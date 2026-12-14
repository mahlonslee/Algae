"""One MAG per species: group the selected MAGs by whole-genome ANI and keep the best of each group.

ENA asks for "only one MAG per species within a biome". The pairwise comparison uses the
project's own genome_ani (windowed k-mer ANI, Xu's 95% over 25% rule): the MAGs are sketched
into a throwaway database and each is searched against all the others. Without genome_ani, MAGs
are grouped only when their ANI to the published catalog named the same genome.
"""

from __future__ import annotations

import shutil
import sys
import tempfile
from pathlib import Path


class UnionFind:
    def __init__(self, items):
        self.p = {x: x for x in items}

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[max(ra, rb)] = min(ra, rb)


def import_genome_ani(src: Path | None = None):
    if src and str(src) not in sys.path:
        sys.path.insert(0, str(src))
    try:
        from genome_ani import catalog, db, search  # noqa: F401
        return catalog, db, search
    except ImportError:
        return None


def pairwise(fastas: dict[str, Path], *, min_ani: float, min_af: float, threads: int = 1,
             genome_ani_src: Path | None = None, log=print) -> list[tuple[str, str, float, float]] | None:
    """Pairs (a, b, ani, af) at or above the species line, or None when genome_ani is not available."""
    mods = import_genome_ani(genome_ani_src)
    if mods is None:
        return None
    catalog, db, search = mods
    if len(fastas) < 2:
        return []
    tmp = Path(tempfile.mkdtemp(prefix="mag_derep_"))
    try:
        # file names decide the genome ids in genome_ani: copy under the key (sanitised)
        names, files = {}, []
        inputs = tmp / "in"
        inputs.mkdir()
        for i, (key, f) in enumerate(sorted(fastas.items())):
            gid = f"g{i:05d}"
            names[gid] = key
            suffix = ".fa.gz" if f.name.lower().endswith(".gz") else ".fa"
            dst = inputs / (gid + suffix)
            shutil.copyfile(f, dst)
            files.append(dst)
        added = catalog.add_local(tmp / "db", files, threads=threads, log=lambda *_: None)
        if added.get("failed"):
            log(f"dereplication: could not sketch {len(added['failed'])} MAGs: {added['failed'][0].get('error')}")
            return None
        db.build_index(tmp / "db")
        res = search.search(tmp / "db", files, threads=threads, candidates=len(files) + 1,
                            min_ani=min_ani, min_af=min_af)
        out = []
        for r in res:
            if r.call == "not_assessed":
                # too little of this MAG could be assessed (mostly short contigs): its AF covers only
                # the assessed part, so its hits do not make a pair (the other MAG's search still may)
                continue
            a = names.get(r.name, r.name)
            for h in r.hits:
                b = names.get(h.ref.id, h.ref.id)
                if a == b or h.ani is None:
                    continue
                if h.ani >= min_ani and h.af_query >= min_af:
                    out.append((a, b, round(h.ani, 2), round(h.af_query, 1)))
        log(f"dereplication: {len(fastas)} MAGs compared, {len(out)} same-species pairs")
        return out
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def quality(m: dict) -> float:
    """Completeness - 5 x contamination (the usual MAG quality score), then N50 as the tie-break."""
    c = float(m.get("completeness") or 0)
    k = float(m.get("contamination") or 0)
    return c - 5 * k


def groups(keys: list[str], pairs: list[tuple[str, str, float, float]], same_ref: dict[str, str]) -> dict[str, str]:
    """key -> group id. Pairs from the pairwise ANI, plus MAGs whose catalog ANI named the same genome."""
    uf = UnionFind(keys)
    for a, b, *_ in pairs:
        if a in uf.p and b in uf.p:
            uf.union(a, b)
    by_ref: dict[str, str] = {}
    for k in keys:
        ref = same_ref.get(k)
        if ref:
            if ref in by_ref:
                uf.union(k, by_ref[ref])
            else:
                by_ref[ref] = k
    return {k: uf.find(k) for k in keys}
