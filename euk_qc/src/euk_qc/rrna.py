"""Nuclear rRNA genes (18S, 5.8S, 28S) without barrnap: `euk_qc scan-rrna`.

The HQ tier needs a nuclear 18S or 28S on the bin's nuclear contigs. barrnap
(Perl + nhmmer) is the usual way to find them, but neither runs on native
Windows, so the pilot never passed --rrna and every bin stopped at MQ. This
module finds them with blastn, which the PC already has for algae_markers:

* A seed panel (data/rrna_seeds.fasta.gz, built by scripts/make_rrna_seeds.py)
  holds nuclear 18S, 5.8S and 28S seeds plus decoys: plastid, mitochondrial,
  bacterial and archaeal 16S and 23S. All seeds are searched against the
  contigs, the hits are grouped into loci (one stretch of one contig), and
  each locus goes to the class of its best seed. So a plastid 23S or a
  bacterial 16S on a contig never counts as a nuclear rRNA.
* A locus counts as found when its best seed is covered over at least
  `min_seed_coverage` of its length (barrnap's default --reject is 0.25),
  scores `min_margin` times the best seed of any other class, and the
  contig is not shorter than `min_locus_bp`.

Output: rrna.tsv with one row per locus, readable by `euk_qc run --rrna`
(its first two columns are contig and type), plus rrna.gff3 in barrnap's
format. Coordinates are 1-based, inclusive.

Arrays of rRNA genes are present in tens to thousands of copies and often
collapse into short high-depth contigs that the binner leaves out. See
link.py for finding them outside the bins.
"""

from __future__ import annotations

import gzip
import os
import shutil
import subprocess
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path

NUCLEAR_TYPES = ("18S", "5.8S", "28S")
SEED_FILE = Path(__file__).with_name("data") / "rrna_seeds.fasta.gz"

# seed class -> (rRNA type written to the output, compartment)
CLASS_TYPES = {
    "18S_nuclear": ("18S", "nuclear"),
    "5.8S_nuclear": ("5.8S", "nuclear"),
    "28S_nuclear": ("28S", "nuclear"),
    "16S_plastid": ("16S", "plastid"),
    "16S_mito": ("16S", "mitochondrion"),
    "16S_bacteria": ("16S", "prokaryote"),
    "23S_bacteria": ("23S", "prokaryote"),
    "23S_archaea": ("23S", "prokaryote"),
}

BLAST_FIELDS = "qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen"

TSV_COLUMNS = ["contig", "type", "compartment", "start", "end", "strand", "length", "seed_class",
               "seed", "seed_coverage", "bits", "pident", "runner_up_class", "runner_up_bits",
               "partial", "touches_contig_end", "contig_length", "counted"]


class RrnaError(RuntimeError):
    pass


@dataclass
class ScanParams:
    evalue: float = 1e-10
    min_seed_coverage: float = 0.25     # barrnap --reject 0.25
    full_seed_coverage: float = 0.80    # below this a locus is marked partial
    min_margin: float = 1.10            # best class bits / best other class bits
    min_bits: float = 100.0
    min_locus_bp: int = 100
    merge_gap: int = 50                 # hits this close on a contig and strand are one locus
    task: str = "blastn"                # blastn finds 5.8S and divergent 28S; dc-megablast is faster

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class Hit:
    seed: str
    contig: str
    pident: float
    length: int
    qs: int
    qe: int
    lo: int
    hi: int
    strand: str
    bits: float
    qlen: int
    slen: int

    @property
    def seed_class(self) -> str:
        return self.seed.split("__", 1)[0]


@dataclass
class Locus:
    contig: str
    start: int
    end: int
    strand: str
    seed_class: str
    seed: str
    seed_coverage: float
    bits: float
    pident: float
    runner_up_class: str
    runner_up_bits: float
    contig_length: int
    counted: bool = False
    hits: list = field(default_factory=list, repr=False)

    @property
    def type(self) -> str:
        return CLASS_TYPES.get(self.seed_class, ("?", "?"))[0]

    @property
    def compartment(self) -> str:
        return CLASS_TYPES.get(self.seed_class, ("?", "?"))[1]

    @property
    def length(self) -> int:
        return self.end - self.start + 1

    def row(self, p: ScanParams) -> dict:
        return {
            "contig": self.contig, "type": self.type, "compartment": self.compartment,
            "start": self.start, "end": self.end, "strand": self.strand, "length": self.length,
            "seed_class": self.seed_class, "seed": self.seed,
            "seed_coverage": round(self.seed_coverage, 3), "bits": round(self.bits, 1),
            "pident": round(self.pident, 2), "runner_up_class": self.runner_up_class,
            "runner_up_bits": round(self.runner_up_bits, 1),
            "partial": self.seed_coverage < p.full_seed_coverage,
            "touches_contig_end": self.start <= 20 or self.end >= self.contig_length - 20,
            "contig_length": self.contig_length, "counted": self.counted,
        }


# --------------------------------------------------------------------------- blast

def find_tool(name: str, tool_dir: str | None = None) -> str:
    dirs = [d for d in (tool_dir, os.environ.get("EUK_QC_TOOL_DIR"),
                        os.environ.get("ALGAE_MARKERS_TOOL_DIR")) if d]
    for d in dirs:
        hit = shutil.which(name, path=d)
        if hit:
            return hit
    hit = shutil.which(name)
    if not hit:
        raise RrnaError(f"'{name}' not found: install BLAST+ (native Windows builds exist), put it on "
                        "PATH, or pass --tool-dir (algae_markers uses the same BLAST+)")
    return hit


def _scratch(base: str | None) -> Path:
    """A temp folder with no space in its path: BLAST+ cannot use one
    (C:\\LLM Projects\\... has one). Same rule as algae_markers.tools."""
    base = base or os.environ.get("EUK_QC_SCRATCH") or os.environ.get("ALGAE_MARKERS_SCRATCH") \
        or tempfile.gettempdir()
    if " " in str(Path(base).resolve()):
        raise RrnaError(f"the scratch folder '{base}' has a space in its path, which BLAST cannot use; "
                        "set EUK_QC_SCRATCH to a folder without spaces, e.g. C:\\bio\\tmp")
    return Path(tempfile.mkdtemp(prefix="euk_qc_rrna_", dir=base)).resolve()


def iter_fasta(paths):
    """(id, sequence) of every record; .gz is read too."""
    for path in paths:
        op = gzip.open if str(path).endswith(".gz") else open
        name, seq = None, []
        with op(path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    if name is not None:
                        yield name, "".join(seq)
                    name, seq = line[1:].split()[0] if len(line) > 1 else "", []
                elif line:
                    seq.append(line)
        if name is not None:
            yield name, "".join(seq)


def run_blastn(contig_files, out_tsv: Path, *, threads: int = 1, params: ScanParams | None = None,
               seeds: Path | None = None, tool_dir: str | None = None,
               scratch: str | None = None) -> dict[str, int]:
    """Search the seeds against all contigs; returns contig lengths."""
    p = params or ScanParams()
    blastn, makedb = find_tool("blastn", tool_dir), find_tool("makeblastdb", tool_dir)
    work = _scratch(scratch)
    lengths: dict[str, int] = {}
    try:
        db_fa = work / "contigs.fa"
        with open(db_fa, "w", encoding="ascii", newline="\n") as fh:
            for name, seq in iter_fasta(contig_files):
                if name in lengths:
                    raise RrnaError(f"contig name {name} appears twice in the input")
                lengths[name] = len(seq)
                fh.write(f">{name}\n{seq}\n")
        if not lengths:
            out_tsv.write_text("", encoding="utf-8")
            return lengths
        seed_fa = work / "seeds.fa"
        with gzip.open(seeds or SEED_FILE, "rb") as src, open(seed_fa, "wb") as dst:
            shutil.copyfileobj(src, dst)
        _run([makedb, "-in", "contigs.fa", "-dbtype", "nucl", "-blastdb_version", "4",
              "-title", "contigs", "-out", "contigs"], work)
        _run([blastn, "-task", p.task, "-query", "seeds.fa", "-db", "contigs", "-out", "hits.tsv",
              "-outfmt", f"6 {BLAST_FIELDS}", "-evalue", str(p.evalue),
              "-max_target_seqs", "100000", "-max_hsps", "50", "-num_threads", str(max(1, threads))], work)
        shutil.copyfile(work / "hits.tsv", out_tsv)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return lengths


def _run(cmd, cwd: Path) -> None:
    try:
        r = subprocess.run([str(c) for c in cmd], cwd=cwd, capture_output=True)
    except OSError as exc:
        raise RrnaError(f"could not start {cmd[0]}: {exc}") from exc
    if r.returncode:
        raise RrnaError(f"{Path(str(cmd[0])).name} failed ({r.returncode}): "
                        f"{r.stderr.decode('utf-8', 'replace')[-1500:]}")


# --------------------------------------------------------------------------- loci

def parse_hits(text: str) -> list[Hit]:
    hits = []
    for line in text.splitlines():
        f = line.rstrip("\n").split("\t")
        if len(f) < 12 or line.startswith("#"):
            continue
        ss, se = int(f[6]), int(f[7])
        hits.append(Hit(seed=f[0], contig=f[1], pident=float(f[2]), length=int(f[3]),
                        qs=int(f[4]), qe=int(f[5]), lo=min(ss, se), hi=max(ss, se),
                        strand="+" if se >= ss else "-", bits=float(f[9]),
                        qlen=int(f[10]), slen=int(f[11])))
    return hits


def _merged(intervals) -> int:
    total, lo, hi = 0, None, None
    for a, b in sorted(intervals):
        if hi is None or a > hi + 1:
            if hi is not None:
                total += hi - lo + 1
            lo, hi = a, b
        else:
            hi = max(hi, b)
    return total + (hi - lo + 1 if hi is not None else 0)


def _seed_score(hits: list[Hit]) -> tuple[float, float, float]:
    """(bits, seed coverage, identity) of one seed's hits in one locus.

    Hits are added best first and only when they overlap no hit already taken,
    on the seed or on the contig, so a short repeat matching many places of a
    seed (or a collapsed tandem matching one place twice) is counted once."""
    used, bits, aligned, ident = [], 0.0, 0, 0.0
    for h in sorted(hits, key=lambda x: -x.bits):
        if any(min(h.qe, qe) - max(h.qs, qs) > 20 or min(h.hi, hi) - max(h.lo, lo) > 20
               for qs, qe, lo, hi in used):
            continue
        used.append((h.qs, h.qe, h.lo, h.hi))
        bits += h.bits
        aligned += h.length
        ident += h.pident * h.length
    qlen = hits[0].qlen or 1
    return bits, _merged([(u[0], u[1]) for u in used]) / qlen, (ident / aligned if aligned else 0.0)


def call_loci(hits: list[Hit], lengths: dict[str, int], params: ScanParams | None = None) -> list[Locus]:
    """Group hits into loci and give each locus the class of its best seed."""
    p = params or ScanParams()
    by_key: dict[tuple[str, str], list[Hit]] = {}
    for h in hits:
        by_key.setdefault((h.contig, h.strand), []).append(h)
    loci: list[Locus] = []
    for (contig, strand), hs in sorted(by_key.items()):
        hs.sort(key=lambda h: h.lo)
        groups, cur, cur_hi = [], [hs[0]], hs[0].hi
        for h in hs[1:]:
            if h.lo <= cur_hi + p.merge_gap:
                cur.append(h)
                cur_hi = max(cur_hi, h.hi)
            else:
                groups.append(cur)
                cur, cur_hi = [h], h.hi
        groups.append(cur)
        for g in groups:
            loci.extend(_split_by_class(g, contig, strand, lengths, p))
    # opposite strands can both hit one stretch (palindromic bits, decoys): keep the stronger
    loci.sort(key=lambda l: -l.bits)
    kept: list[Locus] = []
    for loc in loci:
        clash = next((k for k in kept if k.contig == loc.contig and
                      min(k.end, loc.end) - max(k.start, loc.start) > 0.5 * min(k.length, loc.length)), None)
        if clash is None:
            kept.append(loc)
    for loc in kept:
        loc.counted = (loc.compartment == "nuclear" and loc.seed_coverage >= p.min_seed_coverage
                       and loc.bits >= p.min_bits and loc.length >= p.min_locus_bp
                       and loc.bits >= p.min_margin * loc.runner_up_bits)
    kept.sort(key=lambda l: (l.contig, l.start))
    return kept


def _split_by_class(group: list[Hit], contig, strand, lengths, p: ScanParams) -> list[Locus]:
    """One run of overlapping hits can hold 18S, 5.8S and 28S side by side (an
    rDNA unit). Each nuclear class claims the span of its own best seed; the
    rest of the run is scored as one locus."""
    out = []
    remaining = list(group)
    while remaining:
        per_seed: dict[str, list[Hit]] = {}
        for h in remaining:
            per_seed.setdefault(h.seed, []).append(h)
        scored = {s: _seed_score(hs) for s, hs in per_seed.items()}
        best_seed = max(scored, key=lambda s: scored[s][0])
        bits, cov, pid = scored[best_seed]
        cls = best_seed.split("__", 1)[0]
        span_hits = per_seed[best_seed]
        lo, hi = min(h.lo for h in span_hits), max(h.hi for h in span_hits)
        # competitors: the best seed of every other class over the same stretch
        rivals: dict[str, float] = {}
        for s, (b, _, _) in scored.items():
            c = s.split("__", 1)[0]
            if c == cls:
                continue
            ov = [h for h in per_seed[s] if min(h.hi, hi) - max(h.lo, lo) > 0]
            if ov:
                rivals[c] = max(rivals.get(c, 0.0), _seed_score(ov)[0])
        ru = max(rivals.items(), key=lambda kv: kv[1]) if rivals else ("", 0.0)
        out.append(Locus(contig=contig, start=lo, end=hi, strand=strand, seed_class=cls, seed=best_seed,
                         seed_coverage=cov, bits=bits, pident=pid, runner_up_class=ru[0],
                         runner_up_bits=ru[1], contig_length=lengths.get(contig, hi), hits=span_hits))
        # drop every hit that sits mostly inside the claimed span
        remaining = [h for h in remaining
                     if min(h.hi, hi) - max(h.lo, lo) < 0.5 * (h.hi - h.lo + 1)]
    return out


# --------------------------------------------------------------------------- output

def write_tsv(loci: list[Locus], path: Path, params: ScanParams | None = None) -> None:
    p = params or ScanParams()
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(TSV_COLUMNS) + "\n")
        for loc in loci:
            r = loc.row(p)
            fh.write("\t".join(str(r[c]) for c in TSV_COLUMNS) + "\n")


def write_gff(loci: list[Locus], path: Path, params: ScanParams | None = None) -> None:
    """barrnap-style GFF3 of the counted nuclear loci and the decoy loci."""
    p = params or ScanParams()
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("##gff-version 3\n")
        for loc in loci:
            if loc.compartment == "nuclear" and not loc.counted:
                continue
            name = loc.type.replace(".", "_") + "_rRNA"
            partial = f" (partial)" if loc.seed_coverage < p.full_seed_coverage else ""
            note = f";note=aligned only {loc.seed_coverage:.0%} of the seed" if partial else ""
            fh.write(f"{loc.contig}\teuk_qc_scan_rrna\trRNA\t{loc.start}\t{loc.end}\t{loc.bits:.1f}\t"
                     f"{loc.strand}\t.\tName={name};product={loc.type} ribosomal RNA{partial};"
                     f"compartment={loc.compartment}{note}\n")


def read_counted(path: Path) -> dict[str, set[str]]:
    """contig -> nuclear rRNA types counted, from a scan-rrna TSV."""
    out: dict[str, set[str]] = {}
    with open(path, encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            if row.get("counted") == "True":
                out.setdefault(row["contig"], set()).add(row["type"])
    return out


def scan(contig_files, out_dir: Path, *, threads: int = 1, params: ScanParams | None = None,
         tool_dir: str | None = None, scratch: str | None = None, seeds: Path | None = None,
         hits_tsv: Path | None = None) -> list[Locus]:
    """Search, call and write rrna.tsv, rrna.gff3 and the raw blastn hits."""
    p = params or ScanParams()
    out_dir.mkdir(parents=True, exist_ok=True)
    raw = out_dir / "rrna_hits.tsv"
    if hits_tsv is not None:       # re-call from a finished search (tests, threshold changes)
        lengths = {n: len(s) for n, s in iter_fasta(contig_files)}
        if Path(hits_tsv) != raw:
            shutil.copyfile(hits_tsv, raw)
    else:
        lengths = run_blastn(contig_files, raw, threads=threads, params=p, seeds=seeds,
                             tool_dir=tool_dir, scratch=scratch)
    loci = call_loci(parse_hits(raw.read_text(encoding="utf-8")), lengths, p)
    write_tsv(loci, out_dir / "rrna.tsv", p)
    write_gff(loci, out_dir / "rrna.gff3", p)
    return loci
