"""Name each extracted marker, call novelty and place it on a tree.

Two independent answers are given for every marker, because each fails in
its own way:

1. Best-hit classification. BLAST against the reference set; the lineage is
   the lowest common ancestor of all hits within `tie_window` percent of the
   best identity (or, for near-identical hits, the named genus nearly all of
   them agree on: see `tie_consensus`), cut back to the finest rank the best
   identity supports.
   The best identity alone gives the novelty call (known species, new
   species, new genus ... candidate) from the marker's rank thresholds.
2. Tree placement. The query, its closest references (one per species) and
   a backbone of one reference per class are aligned with MAFFT and a tree
   is built with FastTree (or IQ-TREE). The tree is rooted on the reference
   farthest from the query; the query's sister group, and that group's
   common lineage, is the placement. Support is the local support (FastTree)
   or ultrafast bootstrap (IQ-TREE) of the query + sister clade.

When the two disagree the row is flagged; that is usually a sign of a
chimeric marker, a mislabelled reference, or a lineage with no close
reference at all, which is exactly what deserves a human look.

pplacer and EPA-ng are the usual tools for placement on a fixed tree, but
neither has a native Windows build, so this module builds a small tree per
query instead, which MAFFT and FastTree do in seconds.
"""

from __future__ import annotations

import re
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path

from .fasta import read_fasta, write_fasta
from .mosaic import MosaicParams, check_mosaics
from .newick import parse_newick
from .refdb import RefSet
from .taxonomy import (
    RANK_INDEX,
    RANKS,
    Lineage,
    consistent,
    lca,
    is_placeholder,
    is_unnamed_species,
    lineage_to_str,
    majority_lineage,
)
from .tools import Toolbox, run, run_blast


@dataclass
class PlaceParams:
    blast_task: str = "dc-megablast"
    # As many as the calibration's first pass. BLAST keeps the highest-scoring hits, not the most
    # identical, so a short list can miss the closest reference and the ties that should shorten a name.
    max_target_seqs: int = 1000
    min_query_cov: float = 0.7  # alignment must span this share of the query
    tie_window: float = 0.5  # percent identity below the best still counted
    # Near-identical hits only: when the best identity reaches
    # `tie_consensus_min_identity` and at least `tie_consensus` of the tied
    # hits agree down to a named genus, that lineage is kept even though a
    # few tied references disagree. Otherwise the lineage is the strict LCA of
    # the tied hits. This stops a few synonym or mislabelled references from
    # cutting a known alga back to its subdivision (Phaeodactylum tricornutum:
    # 43 of 47 tied hits, the rest its old name Nitzschia closterium
    # f. minutissima and three Cymbella/Cocconeis records). A majority that
    # only reaches a placeholder (Dinophyceae_XXX, Cryptomonadales_X) never
    # overrules. tie_consensus=1.0 turns this off.
    tie_consensus: float = 0.9
    tie_consensus_min_identity: float = 99.5
    n_neighbours: int = 15  # closest references (one per species) in the tree
    use_backbone: bool = True
    tree: str = "fasttree"  # fasttree | iqtree | none
    check_mosaics: bool = True  # look for chimeras and too-short references (mosaic.py)
    trim_gap_frac: float = 0.5  # drop alignment columns with more gaps than this
    threads: int = 4
    # References longer than this are left out of trees: they carry introns
    # or flanking genome and would bloat the alignment (PR2 has 18S records
    # up to ~8 kb). They still count for best-hit naming.
    max_tree_ref_len: dict = field(default_factory=lambda: {"18S": 2400, "16S_plastid": 1800, "rbcL": 1700})


@dataclass
class Hit:
    ref: str
    pident: float
    aln_len: int
    qcov: float
    bits: float


@dataclass
class Placement:
    locus_id: str
    marker: str
    query_length: int
    n_hits: int = 0
    best_ref: str = ""
    best_identity: float | None = None
    best_ref_lineage: str = ""
    blast_lineage: str = ""
    blast_rank: str = ""
    novelty: str = "no_reference_hit"
    tree_lineage: str = ""
    tree_rank: str = ""
    tree_support: float | None = None
    sister_size: int = 0
    nearest_refs: list[str] = field(default_factory=list)
    nearest_distance: float | None = None
    tree_file: str = ""
    flags: list[str] = field(default_factory=list)
    chimera_parents: list[str] = field(default_factory=list)  # left and right parent, when possible_chimera
    chimera_breakpoint: int | None = None
    closer_partial_ref: str = ""  # when closer_partial_reference
    closer_partial_identity: float | None = None

    def to_dict(self) -> dict:
        return asdict(self)


def blast_queries(
    queries: dict[str, str], ref: RefSet, tools: Toolbox, p: PlaceParams, work: Path
) -> dict[str, list[Hit]]:
    qfile = work / f"{ref.marker}_queries.fasta"
    write_fasta(qfile, queries.items())
    out = work / f"{ref.marker}_hits.tsv"
    run_blast(tools, "blastn", ref.db, qfile, out, [
        "-task", p.blast_task, "-outfmt", "6 qseqid sseqid pident length qstart qend bitscore qlen",
        "-max_target_seqs", str(p.max_target_seqs), "-max_hsps", "1",
        "-evalue", "1e-20", "-num_threads", str(p.threads),
    ])
    hits: dict[str, list[Hit]] = {q: [] for q in queries}
    for line in out.read_text(encoding="utf-8").splitlines():
        f = line.split("\t")
        if len(f) < 8:
            continue
        qlen = int(f[7])
        span = abs(int(f[5]) - int(f[4])) + 1
        hits[f[0]].append(Hit(ref=f[1], pident=float(f[2]), aln_len=int(f[3]), qcov=span / qlen, bits=float(f[6])))
    return hits


def classify(hits: list[Hit], ref: RefSet, p: PlaceParams, pl: Placement) -> list[Hit]:
    """Fill the best-hit fields of `pl`; return the hits that passed coverage."""
    valid = [h for h in hits if h.qcov >= p.min_query_cov and h.ref in ref.taxonomy]
    pl.n_hits = len(valid)
    if not valid:
        if hits:
            pl.flags.append("no_full_length_hit")
        return valid
    valid.sort(key=lambda h: (-h.pident, -h.bits))
    best = valid[0]
    pl.best_ref = best.ref
    pl.best_identity = round(best.pident, 2)
    pl.best_ref_lineage = lineage_to_str(ref.taxonomy[best.ref])
    tied = [ref.taxonomy[h.ref] for h in valid if h.pident >= best.pident - p.tie_window]
    lineage = strict = lca(tied)
    if p.tie_consensus < 1.0 and best.pident >= p.tie_consensus_min_identity:
        majority = majority_lineage(tied, p.tie_consensus)
        genus = RANK_INDEX["genus"]
        if len(majority) > max(len(strict), genus) and not is_placeholder(majority[genus]):
            lineage = majority
    th = ref.thresholds_for(ref.taxonomy[best.ref])
    rank = th.deepest_rank(best.pident)
    # Ranks above class are always kept; below that only what identity supports.
    max_depth = RANK_INDEX[rank] + 1 if rank else RANK_INDEX["class"]
    lineage = lineage[:max_depth]
    if len(lineage) > len(strict):
        # named past the point where every tied hit agrees: say so
        pl.flags.append("minority_tied_hits_overruled")
    pl.blast_lineage = lineage_to_str(lineage)
    pl.blast_rank = RANKS[len(lineage) - 1] if lineage else ""
    pl.novelty = th.novelty(best.pident)
    # PR2 names environmental sequences '<taxon>_sp.' or '<taxon>_X...', and
    # GenBank '<genus>_sp._<strain>' or 'uncultured_<genus>'. A close match to one of those means "seen before, never named or
    # genome-sequenced", which is worth knowing before claiming novelty.
    if is_unnamed_species(ref.taxonomy[best.ref][-1]):
        pl.flags.append("best_hit_unnamed")
    return valid


def _trim(aln: dict[str, str], max_gap_frac: float) -> dict[str, str]:
    names = list(aln)
    if not names:
        return aln
    L = len(aln[names[0]])
    keep = []
    for i in range(L):
        gaps = sum(1 for n in names if aln[n][i] == "-")
        if gaps / len(names) <= max_gap_frac:
            keep.append(i)
    return {n: "".join(aln[n][i] for i in keep) for n in names}


def _clean_aln(seq: str) -> str:
    return "".join(c if c in "ACGT-" else ("-" if c == "." else "N") for c in seq.upper())


def build_tree(
    query_seq: str,
    neighbour_ids: list[str],
    ref: RefSet,
    ref_seqs: dict[str, str],
    tools: Toolbox,
    p: PlaceParams,
    work: Path,
    tag: str,
) -> tuple[str, dict[str, str]]:
    """Align and build a tree; return (newick text, leaf name -> ref id).

    With a precomputed backbone alignment (made by build-ref) the query and
    its neighbours are added to it with `mafft --add --keeplength`, which
    takes about a second; aligning everything from scratch takes minutes.
    """
    max_len = p.max_tree_ref_len.get(ref.marker, 10**9)
    neighbours = [i for i in dict.fromkeys(neighbour_ids) if i in ref_seqs and len(ref_seqs[i]) <= max_len]
    backbone_aln = ref.backbone_alignment() if p.use_backbone else {}
    leaf_to_ref: dict[str, str] = {}
    aligned = work / f"{tag}.aln.fasta"
    if backbone_aln:
        bb_named = {}
        for k, (rid, seq) in enumerate(backbone_aln.items(), 1):
            leaf_to_ref[f"B{k}"] = rid
            bb_named[f"B{k}"] = seq
        new = [("QUERY", query_seq)]
        for k, rid in enumerate((i for i in neighbours if i not in backbone_aln), 1):
            leaf_to_ref[f"R{k}"] = rid
            new.append((f"R{k}", ref_seqs[rid]))
        bb_file = work / f"{tag}.backbone.fasta"
        new_file = work / f"{tag}.new.fasta"
        write_fasta(bb_file, bb_named.items())
        write_fasta(new_file, new)
        run([tools.find("mafft"), "--add", str(new_file.resolve()), "--keeplength", "--thread", str(p.threads),
             "--quiet", str(bb_file.resolve())], stdout_path=aligned)
    else:
        ids = list(dict.fromkeys(neighbours + ([i for i in ref.backbone if i in ref_seqs] if p.use_backbone else [])))
        leaf_to_ref = {f"R{k}": rid for k, rid in enumerate(ids, 1)}
        unaligned = work / f"{tag}.fasta"
        write_fasta(unaligned, [("QUERY", query_seq)] + [(leaf, ref_seqs[rid]) for leaf, rid in leaf_to_ref.items()])
        run([tools.find("mafft"), "--auto", "--thread", str(p.threads), "--quiet", str(unaligned.resolve())],
            stdout_path=aligned)
    aln = {h.split()[0]: _clean_aln(s) for h, s in read_fasta(aligned)}
    aln = _trim(aln, p.trim_gap_frac)
    trimmed = work / f"{tag}.trim.fasta"
    write_fasta(trimmed, aln.items())
    if p.tree == "iqtree":
        prefix = work / f"{tag}.iq"
        run([tools.find("iqtree"), "-s", str(trimmed.resolve()), "-m", "GTR+F+G4", "-B", "1000",
             "-T", str(p.threads), "--prefix", str(prefix.resolve()), "-quiet", "-redo"])
        newick = Path(str(prefix) + ".treefile").read_text(encoding="utf-8")
    else:
        out = work / f"{tag}.nwk"
        run([tools.find("fasttree"), "-nt", "-gtr", "-gamma", "-quiet", "-nopr", str(trimmed.resolve())],
            stdout_path=out)
        newick = out.read_text(encoding="utf-8")
    return newick, leaf_to_ref


def tree_placement(newick: str, leaf_to_ref: dict[str, str], ref: RefSet, pl: Placement,
                   support_scale: float = 1.0) -> None:
    """support_scale: 100 for IQ-TREE UFBoot (0-100), 1 for FastTree local support (0-1)."""
    tree = parse_newick(newick)
    dist = tree.distances_from("QUERY")
    ordered = sorted(dist.items(), key=lambda kv: kv[1])
    if not ordered:
        return
    pl.nearest_refs = [leaf_to_ref[leaf] for leaf, _ in ordered[:3]]
    pl.nearest_distance = round(ordered[0][1], 4)
    outgroup = ordered[-1][0]
    sister, support = tree.sister("QUERY", outgroup)
    lineages: list[Lineage] = [ref.taxonomy[leaf_to_ref[s]] for s in sister if s in leaf_to_ref]
    lin = lca(lineages)
    pl.sister_size = len(sister)
    pl.tree_lineage = lineage_to_str(lin)
    pl.tree_rank = RANKS[len(lin) - 1] if lin else ""
    if support is not None:
        pl.tree_support = round(support / support_scale, 3)


def place_markers(
    queries: dict[str, str],
    ref: RefSet,
    tools: Toolbox,
    params: PlaceParams | None = None,
    work_dir: Path | None = None,
    tree_dir: Path | None = None,
) -> list[Placement]:
    """Place several sequences of one marker. `queries` maps locus id -> sequence."""
    p = params or PlaceParams()
    if not queries:
        return []
    own_tmp = None
    if work_dir is None:
        own_tmp = tempfile.TemporaryDirectory(prefix="algae_place_")
        work_dir = Path(own_tmp.name)
    try:
        work_dir.mkdir(parents=True, exist_ok=True)
        # BLAST-safe query names.
        qnames = {f"q{i}": lid for i, lid in enumerate(queries, 1)}
        seqs = {qn: queries[lid] for qn, lid in qnames.items()}
        hits = blast_queries(seqs, ref, tools, p, work_dir)
        placements = []
        wanted: dict[str, list[str]] = {}
        for qn, lid in qnames.items():
            pl = Placement(locus_id=lid, marker=ref.marker, query_length=len(seqs[qn]))
            valid = classify(hits[qn], ref, p, pl)
            pool = valid or sorted(hits[qn], key=lambda h: -h.bits)
            neighbours, seen_species = [], set()
            for h in pool:
                lin = ref.taxonomy.get(h.ref)
                if lin is None or lin[-1] in seen_species:
                    continue
                seen_species.add(lin[-1])
                neighbours.append(h.ref)
                if len(neighbours) >= p.n_neighbours:
                    break
            wanted[qn] = neighbours
            placements.append((qn, pl))
        if p.check_mosaics:
            _check_mosaics(placements, seqs, ref, tools, p, work_dir)
        if p.tree != "none":
            needed = set(ref.backbone if p.use_backbone and not ref.backbone_alignment() else [])
            for ids in wanted.values():
                needed.update(ids)
            ref_seqs = ref.sequences(needed)
            for qn, pl in placements:
                if not wanted[qn] and not p.use_backbone:
                    continue
                tag = f"{ref.marker}_{qn}"
                newick, leaf_to_ref = build_tree(seqs[qn], wanted[qn], ref, ref_seqs, tools, p, work_dir, tag)
                if tree_dir is not None:
                    tree_dir.mkdir(parents=True, exist_ok=True)
                    safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in pl.locus_id)
                    tf = tree_dir / f"{safe}.nwk"
                    tf.write_text(_rename_leaves(newick, leaf_to_ref, ref), encoding="utf-8")
                    pl.tree_file = str(tf)
                tree_placement(newick, leaf_to_ref, ref, pl,
                               support_scale=100.0 if p.tree == "iqtree" else 1.0)
        for _, pl in placements:
            _flag(pl)
        return [pl for _, pl in placements]
    finally:
        if own_tmp is not None:
            own_tmp.cleanup()


def _check_mosaics(placements: list[tuple[str, Placement]], seqs: dict[str, str], ref: RefSet, tools: Toolbox,
                   p: PlaceParams, work: Path) -> None:
    """Flag low identities that come from a chimera or a too-short reference.
    Loci already at known-species identity are skipped: they claim nothing."""
    doubtful = {qn: pl for qn, pl in placements if pl.novelty != "known_species"}
    results = check_mosaics({qn: seqs[qn] for qn in doubtful}, {qn: pl.best_ref for qn, pl in doubtful.items()},
                            ref, tools, work, MosaicParams(threads=p.threads))
    for qn, r in results.items():
        pl = doubtful[qn]
        if r.chimera:
            pl.flags.append("possible_chimera")
            pl.chimera_parents = [r.left_ref, r.right_ref]
            pl.chimera_breakpoint = r.breakpoint
        if r.partial_ref:
            pl.flags.append("closer_partial_reference")
            pl.closer_partial_ref = r.partial_ref
            pl.closer_partial_identity = r.partial_identity


def _rename_leaves(newick: str, leaf_to_ref: dict[str, str], ref: RefSet) -> str:
    """Readable leaf names for the saved tree: refid|genus_species."""

    def sub(m: re.Match) -> str:
        leaf = m.group(1)
        rid = leaf_to_ref.get(leaf)
        if rid is None:
            return m.group(0)
        sp = ref.taxonomy[rid][-1]
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", f"{rid}|{sp}")
        return m.group(0).replace(leaf, name, 1)

    return re.sub(r"(?<=[(,])([RB]\d+)(?=[:,)])", sub, newick)


def _flag(pl: Placement) -> None:
    if pl.blast_lineage and pl.tree_lineage:
        b = tuple(pl.blast_lineage.split(";"))
        t = tuple(pl.tree_lineage.split(";"))
        if not consistent(b, t):
            pl.flags.append("tree_disagrees_with_best_hit")
    # Support is meaningless when the query is identical to its neighbours.
    if pl.tree_support is not None and pl.tree_support < 0.7 and (pl.nearest_distance or 0) > 0.01:
        pl.flags.append("weak_tree_support")
