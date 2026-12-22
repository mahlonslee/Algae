"""Per-contig taxon votes from DIAMOND (blastx on contigs, or blastp on
predicted proteins), in the spirit of CAT/BAT and GUNC.

Expected DIAMOND columns (the default, override with `columns`):
    qseqid sseqid pident length qstart qend evalue bitscore staxids
Run with, for example:
    diamond blastx -q bin.fa -d ref.dmnd -o hits.tsv --range-culling -F 15 \
        --top 10 --outfmt 6 qseqid sseqid pident length qstart qend evalue bitscore staxids
If staxids is absent or empty, the subject id is looked up in the taxonomy
instead (useful with a lineage TSV keyed by subject id).
"""

from __future__ import annotations

import re
import statistics
from dataclasses import dataclass, field
from pathlib import Path

from .readers import open_text
from .taxonomy import EMPTY, RANKS, Lineage, Taxonomy, lca

DEFAULT_COLUMNS = ["qseqid", "sseqid", "pident", "length", "qstart", "qend",
                   "evalue", "bitscore", "staxids"]


@dataclass
class Hit:
    subject: str
    key: str            # taxid or subject id used for the lineage
    pident: float
    bitscore: float
    qstart: int
    qend: int


@dataclass
class Locus:
    lineage: Lineage
    weight: float               # best bitscore
    pident: float               # identity of the best hit
    organelle: str | None       # 'plastid' / 'mitochondrion' if the top hits are organelle-encoded


@dataclass
class ContigVote:
    contig: str
    loci: list = field(default_factory=list)
    lineage: Lineage = EMPTY

    @property
    def n_loci(self) -> int:
        return len(self.loci)

    @property
    def weight(self) -> float:
        return sum(l.weight for l in self.loci)

    def clade_support(self, names) -> tuple[float, float | None]:
        """Share of vote weight whose locus lineage lies inside any of `names`,
        and the median identity of those loci."""
        total = self.weight
        if total <= 0:
            return 0.0, None
        inside = [l for l in self.loci if l.lineage.has_clade(names)]
        frac = sum(l.weight for l in inside) / total
        pid = statistics.median(l.pident for l in inside) if inside else None
        return frac, pid

    def domain_support(self) -> dict:
        """Share of vote weight per domain kind: 'eukaryote' (the locus's top hits are all
        eukaryotes), 'prokaryote' (all Bacteria or Archaea), 'mixed' (the top hits span
        domains, so the locus LCA has no domain) and 'other' (viruses). A bacterial gene with
        a eukaryote reference protein among its top hits (a bacterial contaminant in a
        eukaryote reference set, or a gene transfer) is 'mixed'."""
        out = {"eukaryote": 0.0, "prokaryote": 0.0, "mixed": 0.0, "other": 0.0}
        total = self.weight
        if total <= 0:
            return out
        for l in self.loci:
            out[_domain_kind(l.lineage.at("domain"))] += l.weight
        return {k: v / total for k, v in out.items()}

    def organelle_support(self) -> tuple[float, str | None]:
        total = self.weight
        if total <= 0:
            return 0.0, None
        by_type: dict[str, float] = {}
        for l in self.loci:
            if l.organelle:
                by_type[l.organelle] = by_type.get(l.organelle, 0.0) + l.weight
        if not by_type:
            return 0.0, None
        kind = max(sorted(by_type), key=by_type.get)
        return sum(by_type.values()) / total, kind


PROKARYOTE_DOMAINS = ("Bacteria", "Archaea")


def _domain_kind(domain: str | None) -> str:
    if domain == "Eukaryota":
        return "eukaryote"
    if domain in PROKARYOTE_DOMAINS:
        return "prokaryote"
    return "mixed" if domain is None else "other"


def _protein_to_contig(qseqid: str, contigs: set[str]) -> str | None:
    if qseqid in contigs:
        return qseqid
    if "|" in qseqid:                       # MetaEuk: TCS|contig|strand|...
        for part in qseqid.split("|")[1:2] + qseqid.split("|")[:1]:
            if part in contigs:
                return part
    m = re.match(r"^(.*)_\d+$", qseqid)     # Prodigal / pyrodigal: contig_7
    if m and m.group(1) in contigs:
        return m.group(1)
    return None


def read_diamond(path: str | Path, contigs: set[str], columns=None) -> dict[str, dict[str, list[Hit]]]:
    """Returns contig -> query -> hits, for queries that map to `contigs`."""
    columns = columns or DEFAULT_COLUMNS
    idx = {name: i for i, name in enumerate(columns)}
    for need in ("qseqid", "sseqid", "bitscore"):
        if need not in idx:
            raise ValueError(f"DIAMOND columns must include {need}")
    out: dict[str, dict[str, list[Hit]]] = {}
    with open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            row = line.rstrip("\r\n").split("\t")
            q = row[idx["qseqid"]]
            contig = _protein_to_contig(q, contigs)
            if contig is None:
                continue
            key = ""
            if "staxids" in idx and len(row) > idx["staxids"]:
                key = row[idx["staxids"]].split(";")[0].strip()
            subject = row[idx["sseqid"]]
            hit = Hit(
                subject=subject,
                key=key or subject,
                pident=_f(row, idx.get("pident")),
                bitscore=_f(row, idx["bitscore"]),
                qstart=int(_f(row, idx.get("qstart"))),
                qend=int(_f(row, idx.get("qend"))),
            )
            out.setdefault(contig, {}).setdefault(q, []).append(hit)
    return out


def _f(row, i) -> float:
    if i is None or i >= len(row):
        return 0.0
    try:
        return float(row[i])
    except ValueError:
        return 0.0


def _cluster_blastx(hits: list[Hit], overlap: float) -> list[list[Hit]]:
    """Group blastx hits on one contig into loci by query-interval overlap."""
    spans = sorted(hits, key=lambda h: -h.bitscore)
    loci: list[tuple[int, int, list[Hit]]] = []
    for h in spans:
        lo, hi = sorted((h.qstart, h.qend))
        placed = False
        for i, (a, b, members) in enumerate(loci):
            inter = min(hi, b) - max(lo, a)
            shorter = max(1, min(hi - lo, b - a))
            if inter / shorter >= overlap:
                members.append(h)
                placed = True
                break
        if not placed:
            loci.append((lo, hi, [h]))
    return [m for _, _, m in loci]


def build_votes(raw: dict[str, dict[str, list[Hit]]], taxonomy: Taxonomy,
                params, organelle_subjects: dict[str, str] | None = None) -> dict[str, ContigVote]:
    organelle_subjects = organelle_subjects or {}
    # dropped before the loci are built, so a mislabelled protein cannot set a locus's best
    # score or its LCA; a locus with no other hit has no vote
    ignored = tuple(f"{s}_" for s in params.ignore_eukprot_sets)
    if ignored:
        raw = {contig: {q: [h for h in hits if not h.subject.startswith(ignored)]
                        for q, hits in queries.items()}
               for contig, queries in raw.items()}
    taxonomy.prepare({h.key for qs in raw.values() for hs in qs.values() for h in hs})
    votes: dict[str, ContigVote] = {}
    for contig, queries in raw.items():
        vote = ContigVote(contig)
        groups: list[list[Hit]] = []
        for q, hits in queries.items():
            if q == contig:
                groups.extend(_cluster_blastx(hits, params.locus_overlap))
            else:
                groups.append(hits)
        for hits in groups:
            if not hits:
                continue
            best = max(h.bitscore for h in hits)
            top = [h for h in hits if h.bitscore >= params.top_hit_fraction * best]
            lins = [taxonomy.lineage(h.key) for h in top]
            lins = [l for l in lins if l is not None]
            if not lins:
                continue
            org = [organelle_subjects.get(h.subject) for h in top]
            org_kind = None
            if org and sum(1 for o in org if o) * 2 > len(org):
                kinds = [o for o in org if o]
                org_kind = max(sorted(set(kinds)), key=kinds.count)
            best_hit = max(top, key=lambda h: h.bitscore)
            vote.loci.append(Locus(lca(lins), best, best_hit.pident, org_kind))
        vote.lineage = consensus(vote.loci, params.contig_majority)
        votes[contig] = vote
    return votes


def consensus(loci: list[Locus], majority: float) -> Lineage:
    """Walk down the ranks; keep a name while it holds more than `majority`
    of the total vote weight (CAT's rule).

    A locus with no name at a rank but one deeper is in a lineage without that rank (NCBI
    gives diatoms, red algae and haptophytes no kingdom). When such loci hold the majority
    the rank is left empty and the walk goes on with them, as in core.bin_lineage. Without
    this, one Viridiplantae hit on a diatom contig ended the walk at the domain."""
    total = sum(l.weight for l in loci)
    if total <= 0:
        return EMPTY
    ranks: list = []
    active = list(loci)
    for i in range(len(RANKS)):
        tally: dict[str, float] = {}
        skip = 0.0
        for l in active:
            name = l.lineage.ranks[i]
            if name:
                tally[name] = tally.get(name, 0.0) + l.weight
            elif any(l.lineage.ranks[i + 1:]):
                skip += l.weight
        if not tally:
            ranks.append(None)
            continue
        name = max(sorted(tally), key=tally.get)
        if tally[name] / total > majority:
            ranks.append(name)
            # keep the loci that name it and those named no deeper. A locus with no name
            # here but one deeper is in a lineage without this rank: it must not go on to
            # name the ranks below (p__Evosea;c__Chrysophyceae)
            active = [l for l in active if l.lineage.ranks[i] == name or not any(l.lineage.ranks[i:])]
        elif skip / total > majority:
            ranks.append(None)          # the majority's lineage has no such rank
            active = [l for l in active if not l.lineage.ranks[i]]
        else:
            ranks.extend([None] * (len(RANKS) - i))
            break
    clades = set()
    for c in {c for l in loci for c in l.lineage.clades}:
        if sum(l.weight for l in loci if c in l.lineage.clades) / total > majority:
            clades.add(c)
    return Lineage(tuple(ranks), frozenset(clades))


def read_organelle_subjects(path: str | Path) -> dict[str, str]:
    """subject id <tab> plastid|mitochondrion: the reference proteins that are
    encoded in an organelle genome (for example from RefSeq plastid and
    mitochondrion protein files)."""
    out = {}
    with open_text(path) as fh:
        for line in fh:
            row = line.rstrip("\r\n").split("\t")
            if len(row) < 2 or line.startswith("#"):
                continue
            kind = row[1].strip().lower()
            if kind.startswith("pla") or kind.startswith("chl"):
                out[row[0].strip()] = "plastid"
            elif kind.startswith("mit"):
                out[row[0].strip()] = "mitochondrion"
    return out
