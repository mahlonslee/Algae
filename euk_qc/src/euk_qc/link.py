"""Nuclear rRNA left outside the bins: `euk_qc link-rrna`.

An alga's rRNA genes sit in tandem arrays of tens to thousands of copies. The
assembler collapses an array into a few short unitigs at tens to thousands of
times the nuclear depth, and the binner, which groups by depth and
composition, then leaves them out of the alga's bin (all three batch 0
controls lost some or all of theirs; Chlamydomonas lost all of them). This
step finds those unitigs in the assembly graph and links them back to a bin
through the graph itself:

1. Every unitig of the graph (unitig_graph.gfa, S lines) that is not part of
   a kept bin's contig (contigs.paths.tsv) is scanned for rRNA with
   `scan-rrna`'s blastn search and seed panel.
2. The unitigs carrying a counted nuclear 18S, 5.8S or 28S, plus the unbinned
   unitigs within `max_hops` GFA edges of them (the ITS and IGS spacers of
   the same unit), form an rDNA component.
3. The component's contacts with binned unitigs are counted: each GFA edge
   (an overlap the assembler saw in the reads) weighs `gfa_edge_weight`, and
   read pairs from unitig_links.tsv weigh one per pair.
4. The component is linked to a bin when that bin holds at least `min_share`
   of the contact weight and at least `min_weight` of it. Otherwise it is
   reported as unlinked or ambiguous, with the contacts listed.

Output rrna_links.tsv, one row per component and bin contacted; `euk_qc run
--rrna-links` reads it, and the HQ rule accepts a linked 18S or 28S when
`hq_accepts_linked_rrna` is true (the default). The copy number estimate
(component depth over the bin's median unitig depth) is reported but not
used: a sanity check for a person, since a real array is many times deeper
than the nuclear genome.

Output linked_18s.fa: the unitigs carrying the 18S of each linked component
(>bin|component|unitig), so that the marker step can name them.
"""

from __future__ import annotations

import csv
import statistics
from collections import defaultdict, deque
from dataclasses import asdict, dataclass
from pathlib import Path

from . import rrna as rr

LINK_COLUMNS = ["component", "rrna_types", "rrna_unitigs", "component_unitigs", "component_bp",
                "component_depth", "bin", "status", "contact_weight", "gfa_edges", "read_pairs",
                "share", "bin_median_depth", "copies_estimate", "other_bins", "loci"]


@dataclass
class LinkParams:
    max_hops: int = 3              # unbinned unitigs this many GFA edges from an rRNA unitig join its component
    min_share: float = 0.70        # share of the component's contact weight one bin needs
    min_weight: float = 3.0        # and at least this much of it
    gfa_edge_weight: float = 2.0   # one GFA overlap edge, against one read pair from unitig_links.tsv
    min_unitig_bp: int = 80        # shorter unbinned unitigs are not scanned

    def to_dict(self) -> dict:
        return asdict(self)


def _uid(s: str) -> str:
    s = s.strip()
    return s[1:] if s[:1] == "u" else s


# --------------------------------------------------------------------------- inputs

def read_paths(paths_files, bin_of_contig=None) -> tuple[dict[str, set[str]], dict[str, list[float]]]:
    """unitig -> bins it is used in, and bin -> depths of its unitigs (bp-weighted
    samples), from the solver's contigs.paths.tsv (<contig>\\t<uid><+|->:<len>:<depth>:<flag>,...)."""
    bins_of: dict[str, set[str]] = defaultdict(set)
    depths: dict[str, list[float]] = defaultdict(list)
    for pf in paths_files:
        with open(pf, encoding="utf-8") as fh:
            for line in fh:
                if not line.strip():
                    continue
                contig, _, segs = line.rstrip("\n").partition("\t")
                b = (bin_of_contig or {}).get(contig) or contig.split("_c")[0]
                for seg in segs.split(","):
                    parts = seg.split(":")
                    if not parts[0]:
                        continue
                    u = _uid(parts[0][:-1] if parts[0][-1] in "+-" else parts[0])
                    bins_of[u].add(b)
                    if len(parts) >= 3:
                        try:
                            L, d = int(parts[1]), float(parts[2])
                        except ValueError:
                            continue
                        depths[b].extend([d] * max(1, L // 1000))
    return bins_of, depths


def read_gfa(path: Path, min_bp: int, skip: set[str]):
    """(sequences of unitigs not in `skip` and >= min_bp, adjacency of all unitigs)."""
    seqs: dict[str, str] = {}
    adj: dict[str, set[str]] = defaultdict(set)
    with open(path, encoding="ascii", errors="replace") as fh:
        for line in fh:
            t = line[:1]
            if t == "S":
                p = line.rstrip("\r\n").split("\t")
                u = _uid(p[1])
                if u not in skip and len(p) > 2 and len(p[2]) >= min_bp and p[2] != "*":
                    seqs[u] = p[2]
            elif t == "L":
                p = line.split("\t", 5)
                a, b = _uid(p[1]), _uid(p[3])
                if a != b:
                    adj[a].add(b)
                    adj[b].add(a)
    return seqs, adj


def read_pair_links(path: Path | None) -> dict[str, dict[str, float]]:
    """unitig -> {unitig: read pairs} from bm-graph's unitig_links.tsv."""
    out: dict[str, dict[str, float]] = defaultdict(dict)
    if path is None or not Path(path).is_file():
        return out
    with open(path, encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        col = next((c for c in ("links_s0", "total_links", "pe95_s0", "pe95_total")
                    if rd.fieldnames and c in rd.fieldnames), None)
        if col is None:
            return out
        for row in rd:
            try:
                w = float(row[col] or 0)
            except ValueError:
                continue
            if w <= 0:
                continue
            a, b = _uid(row["u_a"]), _uid(row["u_b"])
            if a == b:
                continue
            out[a][b] = out[a].get(b, 0.0) + w
            out[b][a] = out[b].get(a, 0.0) + w
    return out


def read_unitig_depth(path: Path | None) -> dict[str, float]:
    out: dict[str, float] = {}
    if path is None or not Path(path).is_file():
        return out
    with open(path, encoding="utf-8") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        if not rd.fieldnames or "unitig_id" not in rd.fieldnames or "kmer_cov" not in rd.fieldnames:
            return out
        for row in rd:
            try:
                out[_uid(row["unitig_id"])] = float(row["kmer_cov"])
            except (ValueError, TypeError):
                pass
    return out


# --------------------------------------------------------------------------- linking

def components(rrna_unitigs: set[str], adj, bins_of, max_hops: int) -> list[set[str]]:
    """rRNA unitigs grouped with the unbinned unitigs near them, one set per rDNA component."""
    seen: set[str] = set()
    comps = []
    for start in sorted(rrna_unitigs):
        if start in seen:
            continue
        # hops from the nearest rRNA unitig of the component. A unitig first reached the long way
        # round is walked again when a shorter way turns up, so the result does not depend on the
        # order in which a set yields the neighbours (which changes from one Python run to the next)
        dist, q = {start: 0}, deque([start])
        while q:
            u = q.popleft()
            for v in adj.get(u, ()):
                if v in bins_of:
                    continue
                # another rRNA unitig always joins (same array); spacers only within max_hops
                d = 0 if v in rrna_unitigs else dist[u] + 1
                if d <= max_hops and d < dist.get(v, max_hops + 1):
                    dist[v] = d
                    q.append(v)
        comp = set(dist)
        seen |= comp
        comps.append(comp)
    return comps


def contacts(comp: set[str], adj, pairs, bins_of, p: LinkParams) -> dict[str, list[float]]:
    """bin -> [weight, GFA edges, read pairs] of the component's contacts."""
    out: dict[str, list[float]] = defaultdict(lambda: [0.0, 0, 0.0])
    for u in comp:
        for v in adj.get(u, ()):
            for b in bins_of.get(v, ()):
                out[b][0] += p.gfa_edge_weight
                out[b][1] += 1
        for v, w in pairs.get(u, {}).items():
            for b in bins_of.get(v, ()):
                out[b][0] += w
                out[b][2] += w
    return out


def link(graph_dir: Path, paths_files, out_dir: Path, *, bins_dir: Path | None = None,
         threads: int = 1, scan_params: rr.ScanParams | None = None, params: LinkParams | None = None,
         tool_dir: str | None = None, scratch: str | None = None, hits_tsv: Path | None = None) -> list[dict]:
    p = params or LinkParams()
    sp = scan_params or rr.ScanParams()
    out_dir.mkdir(parents=True, exist_ok=True)
    graph_dir = Path(graph_dir)
    bin_of_contig = {}
    if bins_dir is not None:
        from .cli import _bin_name, find_bins
        for f in find_bins([bins_dir]):
            for name, _ in rr.iter_fasta([f]):
                bin_of_contig[name] = _bin_name(f)
    bins_of, bin_depths = read_paths(paths_files, bin_of_contig)
    seqs, adj = read_gfa(graph_dir / "unitig_graph.gfa", p.min_unitig_bp, set(bins_of))
    pairs = read_pair_links(graph_dir / "unitig_links.tsv")
    depth = read_unitig_depth(graph_dir / "unitig_prof.tsv")

    fa = out_dir / "unbinned_unitigs.fa"
    with open(fa, "w", encoding="ascii", newline="\n") as fh:
        for u, s in seqs.items():
            fh.write(f">u{u}\n{s}\n")
    loci = rr.scan([fa], out_dir / "unbinned_scan", threads=threads, params=sp, tool_dir=tool_dir,
                   scratch=scratch, hits_tsv=hits_tsv)
    fa.unlink()
    by_unitig: dict[str, list] = defaultdict(list)
    for loc in loci:
        if loc.counted:
            by_unitig[_uid(loc.contig)].append(loc)

    rows = []
    linked_18s = []
    for i, comp in enumerate(components(set(by_unitig), adj, bins_of, p.max_hops), 1):
        r_units = sorted(u for u in comp if u in by_unitig)
        types = sorted({l.type for u in r_units for l in by_unitig[u]}, key=rr.NUCLEAR_TYPES.index)
        comp_bp = sum(len(seqs.get(u, "")) for u in comp)
        dvals = [depth[u] for u in r_units if u in depth]
        cdepth = statistics.median(dvals) if dvals else None
        con = contacts(comp, adj, pairs, bins_of, p)
        total = sum(v[0] for v in con.values())
        ranked = sorted(con.items(), key=lambda kv: (-kv[1][0], kv[0]))
        base = {"component": f"rdna{i}", "rrna_types": ",".join(types),
                "rrna_unitigs": ",".join(f"u{u}" for u in r_units), "component_unitigs": len(comp),
                "component_bp": comp_bp, "component_depth": round(cdepth, 1) if cdepth else "",
                "loci": ";".join(f"u{u}:{l.type}:{l.start}-{l.end}:{l.seed_coverage:.2f}"
                                 for u in r_units for l in by_unitig[u])}
        if not ranked:
            rows.append({**base, "bin": "", "status": "unlinked", "contact_weight": 0, "gfa_edges": 0,
                         "read_pairs": 0, "share": "", "bin_median_depth": "", "copies_estimate": "",
                         "other_bins": ""})
            continue
        top_bin, (w, ne, npairs) = ranked[0]
        share = w / total if total else 0.0
        status = "linked" if (share >= p.min_share and w >= p.min_weight) else \
            ("weak" if share >= p.min_share else "ambiguous")
        bd = statistics.median(bin_depths[top_bin]) if bin_depths.get(top_bin) else None
        rows.append({**base, "bin": top_bin, "status": status, "contact_weight": round(w, 1),
                     "gfa_edges": ne, "read_pairs": round(npairs, 1), "share": round(share, 3),
                     "bin_median_depth": round(bd, 1) if bd else "",
                     "copies_estimate": round(cdepth / bd, 1) if (cdepth and bd) else "",
                     "other_bins": ";".join(f"{b}:{v[0]:.0f}" for b, v in ranked[1:6])})
        if status == "linked":
            linked_18s += [(f"{top_bin}|rdna{i}|u{u}", seqs[u]) for u in r_units
                           if any(l.type == "18S" for l in by_unitig[u])]
    write_links(rows, out_dir / "rrna_links.tsv")
    with open(out_dir / LINKED_18S, "w", encoding="ascii", newline="\n") as fh:
        for name, s in linked_18s:
            fh.write(f">{name}\n{s}\n")
    return rows


LINKED_18S = "linked_18s.fa"


def write_links(rows, path: Path) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(LINK_COLUMNS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in LINK_COLUMNS) + "\n")


def read_links(path: Path, statuses=("linked",)) -> dict[str, list[dict]]:
    """bin -> its linked rDNA components, from rrna_links.tsv."""
    out: dict[str, list[dict]] = defaultdict(list)
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("bin") and row.get("status") in statuses:
                out[row["bin"]].append(row)
    return dict(out)
