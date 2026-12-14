"""Find and cut out marker genes (18S, plastid 16S, rbcL) from a genome bin.

Method
------
1. The bin's contigs are renamed c1..cN (BLAST mangles some names) and made
   into a BLAST database in a work folder.
2. A diverse seed panel is searched against it: rRNA seeds with blastn, RbcL
   protein seeds with tblastn (genetic code 11). See scripts/make_seeds.py.
3. Hits are grouped into loci: same contig, same strand, gaps no longer than
   an intron. Seeds of different kinds compete for each locus (nuclear 18S,
   plastid 16S, mitochondrial 16S, bacterial 16S; plastid, cyanobacterial,
   proteobacterial or archaeal rbcL) and the kind with the best collinear
   chain of hits wins. This is what stops a plastid 16S being reported as a
   bacterium and the reverse.
4. The best seed's chain defines the gene: where the contig has much more
   sequence between two hits than the seed does, that extra is an intron
   (group I introns are common in algal 18S, and Euglena rbcL is full of
   them) and is cut out. The ends are extended by the part of the seed that
   did not align, so slightly divergent gene ends are kept.
"""

from __future__ import annotations

import json
import tempfile
import warnings
from dataclasses import asdict, dataclass, field
from importlib import resources
from pathlib import Path

from .fasta import read_fasta, revcomp, seq_id, translate, write_fasta
from .tools import Toolbox, makeblastdb, run_blast

BLAST_FIELDS = "qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen"

# seed class -> marker name used for placement (None = report only)
SEED_CLASS_TO_MARKER = {
    "18S_nuclear": "18S",
    "16S_plastid": "16S_plastid",
    "16S_mito": None,
    "16S_bacteria": None,
    "rbcL_plastid": "rbcL",
    "rbcL_cyanobacteria": None,
    "rbcL_bacteria": None,
    "rbcL_archaea": None,
}


@dataclass
class ExtractParams:
    max_intron: int = 2500  # largest gap between two hits of one gene (nt)
    min_intron: int = 30  # extra contig sequence above which a gap is an intron
    overlap_tol: int = 20  # allowed overlap between chained hits (nt)
    max_extend_rrna: int = 100  # nt added at each end for unaligned seed ends
    max_extend_protein: int = 30  # codons added at each end
    min_aligned_rrna: int = 300  # nt of seed that must align for a locus
    min_aligned_protein: int = 100  # aa of seed that must align
    evalue: float = 1e-10
    threads: int = 4


@dataclass
class Hsp:
    seed: str
    contig: str
    pident: float
    length: int
    qs: int
    qe: int
    lo: int  # contig start, 1-based inclusive
    hi: int  # contig end
    strand: int  # +1 or -1
    bits: float
    qlen: int
    slen: int
    unit: int  # 1 for nucleotide seeds, 3 for protein seeds

    @property
    def seed_class(self) -> str:
        return self.seed.split("__", 1)[0]


@dataclass
class Locus:
    bin: str
    contig: str
    start: int
    end: int
    strand: str
    seed_class: str
    marker: str | None
    seed: str
    seed_coverage: float
    chain_bits: float
    runner_up_class: str | None
    runner_up_bits: float
    introns: list[int] = field(default_factory=list)
    touches_contig_end: bool = False
    internal_stops: int | None = None
    sequence: str = ""
    locus_id: str = ""

    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def partial(self) -> bool:
        return self.seed_coverage < 0.8 or self.touches_contig_end

    def to_dict(self) -> dict:
        d = asdict(self)
        d["length"] = self.length
        d["partial"] = self.partial
        return d


def parse_blast_tab(text: str, unit: int) -> list[Hsp]:
    hsps = []
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split("\t")
        ss, se = int(f[6]), int(f[7])
        hsps.append(
            Hsp(
                seed=f[0],
                contig=f[1],
                pident=float(f[2]),
                length=int(f[3]),
                qs=int(f[4]),
                qe=int(f[5]),
                lo=min(ss, se),
                hi=max(ss, se),
                strand=1 if se >= ss else -1,
                bits=float(f[9]),
                qlen=int(f[10]),
                slen=int(f[11]),
                unit=unit,
            )
        )
    return hsps


def cluster_hsps(hsps: list[Hsp], max_gap: int) -> list[list[Hsp]]:
    """Group hits on the same contig and strand that lie within max_gap."""
    groups: dict[tuple[str, int], list[Hsp]] = {}
    for h in hsps:
        groups.setdefault((h.contig, h.strand), []).append(h)
    clusters: list[list[Hsp]] = []
    for key in sorted(groups):
        hs = sorted(groups[key], key=lambda h: h.lo)
        cur: list[Hsp] = [hs[0]]
        cur_hi = hs[0].hi
        for h in hs[1:]:
            if h.lo <= cur_hi + max_gap:
                cur.append(h)
                cur_hi = max(cur_hi, h.hi)
            else:
                clusters.append(cur)
                cur, cur_hi = [h], h.hi
        clusters.append(cur)
    return clusters


def best_chain(hsps: list[Hsp], max_gap: int, overlap_tol: int) -> tuple[float, list[Hsp]]:
    """Highest-scoring chain of hits that is collinear in seed and contig.

    Hits are ordered along the seed; on the minus strand the contig position
    decreases as the seed position increases.
    """
    hs = sorted(hsps, key=lambda h: (h.qs, h.qe))
    n = len(hs)
    score = [h.bits for h in hs]
    prev = [-1] * n
    for j in range(n):
        b = hs[j]
        for i in range(j):
            a = hs[i]
            if b.qs < a.qe - overlap_tol // b.unit:
                continue
            if b.strand == 1:
                gap = b.lo - a.hi
            else:
                gap = a.lo - b.hi
            if gap < -overlap_tol or gap > max_gap:
                continue
            if score[i] + b.bits > score[j]:
                score[j] = score[i] + b.bits
                prev[j] = i
    if n == 0:
        return 0.0, []
    j = max(range(n), key=lambda k: score[k])
    best = score[j]
    chain = []
    while j >= 0:
        chain.append(hs[j])
        j = prev[j]
    chain.reverse()
    return best, chain


def _merged_span(intervals: list[tuple[int, int]]) -> int:
    total, cur_lo, cur_hi = 0, None, None
    for lo, hi in sorted(intervals):
        if cur_hi is None or lo > cur_hi + 1:
            if cur_hi is not None:
                total += cur_hi - cur_lo + 1
            cur_lo, cur_hi = lo, hi
        else:
            cur_hi = max(cur_hi, hi)
    if cur_hi is not None:
        total += cur_hi - cur_lo + 1
    return total


def build_locus(
    bin_name: str,
    contig_name: str,
    contig_seq: str,
    chain: list[Hsp],
    chain_bits: float,
    runner_up: tuple[str | None, float],
    p: ExtractParams,
) -> Locus:
    """Turn a chain of hits (ordered along the seed) into an extracted gene."""
    unit = chain[0].unit
    strand = chain[0].strand
    clen = len(contig_seq)
    max_ext = p.max_extend_rrna if unit == 1 else p.max_extend_protein * 3

    # Exon segments in contig coordinates, in gene order.
    segments: list[list[int]] = [[chain[0].lo, chain[0].hi]]
    introns: list[int] = []
    for a, b in zip(chain, chain[1:]):
        seed_gap = max(0, (b.qs - a.qe - 1) * unit)
        contig_gap = (b.lo - a.hi - 1) if strand == 1 else (a.lo - b.hi - 1)
        extra = contig_gap - seed_gap
        if extra > p.min_intron:
            introns.append(extra)
            # The seed bases between the two hits are exon that did not
            # align: keep that many contig bases, split across both sides of
            # the intron, and drop only the extra. When the hits overlap on
            # the seed (each ran into the intron), trim the overlap from both
            # sides so it is not written twice.
            overlap = max(0, (a.qe - b.qs + 1) * unit)
            grow_a = (seed_gap + 1) // 2 - (overlap + 1) // 2
            grow_b = seed_gap // 2 - overlap // 2
            if strand == 1:
                segments[-1][1] += grow_a
                segments.append([b.lo - grow_b, b.hi])
            else:
                segments[-1][0] -= grow_a
                segments.append([b.lo, b.hi + grow_b])
        else:
            # Same exon: absorb the gap (or overlap) into the current segment.
            if strand == 1:
                segments[-1][1] = max(segments[-1][1], b.hi)
            else:
                segments[-1][0] = min(segments[-1][0], b.lo)

    # Extend the outer ends by the unaligned seed ends.
    head = min(max_ext, (chain[0].qs - 1) * unit)
    tail = min(max_ext, (chain[-1].qlen - chain[-1].qe) * unit)
    if unit == 3:  # keep the reading frame
        head -= head % 3
        tail -= tail % 3
    touches = False
    if strand == 1:
        new_lo = segments[0][0] - head
        new_hi = segments[-1][1] + tail
        if new_lo < 1:
            new_lo, touches = 1, True
        if new_hi > clen:
            new_hi, touches = clen, True
        segments[0][0], segments[-1][1] = new_lo, new_hi
        seq = "".join(contig_seq[lo - 1 : hi] for lo, hi in segments)
    else:
        new_hi = segments[0][1] + head
        new_lo = segments[-1][0] - tail
        if new_hi > clen:
            new_hi, touches = clen, True
        if new_lo < 1:
            new_lo, touches = 1, True
        segments[0][1], segments[-1][0] = new_hi, new_lo
        seq = "".join(revcomp(contig_seq[lo - 1 : hi]) for lo, hi in segments)

    coverage = _merged_span([(h.qs, h.qe) for h in chain]) / chain[0].qlen
    start = min(s[0] for s in segments)
    end = max(s[1] for s in segments)
    stops = None
    if unit == 3:
        prot = translate(seq)
        stops = prot[:-1].count("*")
    return Locus(
        bin=bin_name,
        contig=contig_name,
        start=start,
        end=end,
        strand="+" if strand == 1 else "-",
        seed_class=chain[0].seed_class,
        marker=SEED_CLASS_TO_MARKER.get(chain[0].seed_class),
        seed=chain[0].seed,
        seed_coverage=round(min(1.0, coverage), 3),
        chain_bits=round(chain_bits, 1),
        runner_up_class=runner_up[0],
        runner_up_bits=round(runner_up[1], 1),
        introns=introns,
        touches_contig_end=touches,
        internal_stops=stops,
        sequence=seq.upper(),
    )


def loci_from_hsps(
    bin_name: str,
    hsps: list[Hsp],
    contigs: dict[str, str],
    names: dict[str, str],
    p: ExtractParams,
) -> list[Locus]:
    loci = []
    for cluster in cluster_hsps(hsps, p.max_intron):
        by_seed: dict[str, list[Hsp]] = {}
        for h in cluster:
            by_seed.setdefault(h.seed, []).append(h)
        scored = []
        for seed, hs in by_seed.items():
            bits, chain = best_chain(hs, p.max_intron, p.overlap_tol)
            scored.append((bits, seed, chain))
        scored.sort(key=lambda t: -t[0])
        bits, seed, chain = scored[0]
        win_class = chain[0].seed_class
        runner = next(((s[2][0].seed_class, s[0]) for s in scored if s[2][0].seed_class != win_class), (None, 0.0))
        aligned = _merged_span([(h.qs, h.qe) for h in chain])
        min_aln = p.min_aligned_rrna if chain[0].unit == 1 else p.min_aligned_protein
        if aligned < min_aln:
            continue
        loci.append(build_locus(bin_name, names[chain[0].contig], contigs[chain[0].contig], chain, bits, runner, p))
    loci = suppress_overlaps(loci)
    loci.sort(key=lambda l: (l.seed_class, l.contig, l.start))
    counts: dict[str, int] = {}
    for loc in loci:
        counts[loc.seed_class] = counts.get(loc.seed_class, 0) + 1
        loc.locus_id = f"{bin_name}:{loc.seed_class}:{counts[loc.seed_class]}"
    return loci


def suppress_overlaps(loci: list[Locus], min_frac: float = 0.3) -> list[Locus]:
    """Where two loci overlap on a contig (either strand) by more than min_frac
    of the shorter, keep only the stronger. Weak opposite-strand or
    other-kind hits over a real gene are artefacts of the seed panel."""
    kept: list[Locus] = []
    for loc in sorted(loci, key=lambda l: -l.chain_bits):
        clash = False
        for k in kept:
            if k.contig != loc.contig:
                continue
            ov = min(k.end, loc.end) - max(k.start, loc.start) + 1
            if ov > min_frac * min(k.end - k.start + 1, loc.end - loc.start + 1):
                clash = True
                break
        if not clash:
            kept.append(loc)
    return kept


def seed_path(name: str) -> Path:
    return Path(str(resources.files("algae_markers") / "data" / name))


def _read_bin_contigs(bin_fasta: Path) -> tuple[dict[str, str], dict[str, str]]:
    """Contigs renamed c1..cN, and each one's own id (the header's first word). A contig with
    an empty header is kept and called unnamed_contig_<n>, n being its place in the file."""
    contigs: dict[str, str] = {}
    names: dict[str, str] = {}
    for i, (header, seq) in enumerate(read_fasta(bin_fasta), 1):
        cid = f"c{i}"
        contigs[cid] = seq.upper()
        names[cid] = seq_id(header)
        if not names[cid]:
            names[cid] = f"unnamed_contig_{i}"
            warnings.warn(f"{bin_fasta}: contig {i} has no name (bare '>' header); "
                          f"called {names[cid]}", stacklevel=2)
    return contigs, names


def extract_bin(
    bin_fasta: Path,
    tools: Toolbox,
    params: ExtractParams | None = None,
    work_dir: Path | None = None,
    bin_name: str | None = None,
    rrna_seeds: Path | None = None,
    rbcl_seeds: Path | None = None,
) -> list[Locus]:
    """Extract every marker locus from one bin FASTA (plain or .gz)."""
    p = params or ExtractParams()
    bin_fasta = Path(bin_fasta)
    bin_name = bin_name or _bin_name(bin_fasta)
    rrna_seeds = rrna_seeds or seed_path("rrna_seeds.fasta")
    rbcl_seeds = rbcl_seeds or seed_path("rbcl_seeds.faa")

    own_tmp = None
    if work_dir is None:
        own_tmp = tempfile.TemporaryDirectory(prefix="algae_markers_")
        work_dir = Path(own_tmp.name)
    try:
        work_dir.mkdir(parents=True, exist_ok=True)
        contigs, names = _read_bin_contigs(bin_fasta)
        recs = list(contigs.items())
        if not recs:
            return []
        write_fasta(work_dir / "bin.fasta", recs)
        makeblastdb(tools, work_dir / "bin.fasta", work_dir / "bindb", "nucl")
        common = ["-outfmt", f"6 {BLAST_FIELDS}", "-evalue", str(p.evalue),
                  "-num_threads", str(p.threads), "-max_target_seqs", "5000"]
        rrna_out = work_dir / "rrna_hits.tsv"
        run_blast(tools, "blastn", work_dir / "bindb", Path(rrna_seeds), rrna_out, ["-task", "blastn", *common])
        prot_out = work_dir / "rbcl_hits.tsv"
        run_blast(tools, "tblastn", work_dir / "bindb", Path(rbcl_seeds), prot_out,
                  ["-db_gencode", "11", "-seg", "no", *common])
        hsps_nt = parse_blast_tab(rrna_out.read_text(encoding="utf-8"), unit=1)
        hsps_aa = parse_blast_tab(prot_out.read_text(encoding="utf-8"), unit=3)
        loci = loci_from_hsps(bin_name, hsps_nt, contigs, names, p)
        loci += loci_from_hsps(bin_name, hsps_aa, contigs, names, p)
        return loci
    finally:
        if own_tmp is not None:
            own_tmp.cleanup()


def _bin_name(path: Path) -> str:
    name = path.name
    for suffix in (".gz", ".fasta", ".fa", ".fna", ".fas"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
    return name


def write_loci(loci: list[Locus], fasta_out: Path, json_out: Path | None = None) -> None:
    write_fasta(fasta_out, ((f"{l.locus_id} contig={l.contig}:{l.start}-{l.end}{l.strand}", l.sequence) for l in loci))
    if json_out:
        json_out.write_text(json.dumps([l.to_dict() for l in loci], indent=1), encoding="utf-8")
