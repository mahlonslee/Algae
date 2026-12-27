"""The organelle track: type the sequences a depth binner leaves outside the
nuclear bins, and pair each plastid and mitochondrion with its nuclear bin.

Plastid and mitochondrial genomes sit at 10 to 1,000 times nuclear depth, so a
depth-based binner puts them in bins of their own (or emits them as closed
circles) instead of with their nucleus. `run` already separates organelle
contigs that stay inside a nuclear bin; this step handles the rest:

1. Each contig of each small bin or circle is classified with the same rules as
   inside a bin (host DNA first, then organelle-encoded protein hits, Tiara,
   cyanobacteria- or alphaproteobacteria-like votes on a circular or deep
   contig, then host, prokaryote and eukaryote). "Deep" is measured against the
   deepest nuclear bin of the sample, so it means deeper than every nucleus.
   A circular or deep contig whose genes vote eukaryote but name no organelle
   is `organelle_untyped`: almost certainly an organelle, type unknown (no
   organelle protein list, no Tiara); the plastid markers placed later can type it.
   Plastid or mitochondrion typed only by the fallback rules (bacteria-like votes, or
   Tiara with no type) adds up per file to no more than MAX_FALLBACK_ORGANELLE_BP;
   above that the file is a bacterial chromosome and those contigs are prokaryote.
2. Each file whose organelle contigs make up most of its length is paired with a
   nuclear bin. First by lineage: the eukaryote-only consensus of the organelle
   genes' votes is compared with each bin's euk_qc lineage (domain to class);
   the bin that agrees to the deepest rank wins, and a tie is left unpaired.
   A bin whose lineage names a different taxon at a shared rank is never a
   candidate. Without a lineage, a file is paired only when the sample has one
   candidate (one algal bin for a plastid, one bin for a mitochondrion) and the
   organelle is at least as deep as that nucleus.
3. Graded tie-break. A clean control or a single-alga culture often yields one
   MQ/HQ nuclear bin and a few LQ scraps (bacteria, a split-off piece of the same
   genome). When the lineage leaves more than one candidate (a tie at the deepest
   rank, or no informative lineage and several bins), the organelle is paired with
   the single candidate graded MQ or HQ, if there is exactly one, and flagged with
   the lower-tier bins it could not rule out. Two or more MQ/HQ candidates stay
   unpaired. Without a lineage the depth rule above still applies.

Pairing across samples by co-occurrence (the plan's longer-term idea) needs
many samples per organelle and is not done here.

Outputs, in --out:
    organelle_contigs.tsv   one row per contig: class and reason
    organelles.tsv          one row per input file: type, size, depth, lineage, pairing
    paired.tsv              one row per nuclear bin: the organelle sequences paired with it
    <bin>.paired_plastid.fa, <bin>.paired_mitochondrion.fa
    unpaired.plastid.fa, unpaired.mitochondrion.fa, unpaired.organelle_untyped.fa
    params.json
"""

from __future__ import annotations

import csv
import fnmatch
from dataclasses import dataclass, field
from pathlib import Path

from .core import ContigCall, _classify_one, _domain, weighted_median
from .params import Params
from .taxonomy import EMPTY, RANKS, Lineage, parse_lineage_string
from .votes import Locus, consensus

ORGANELLE_TYPES = ("plastid", "mitochondrion", "organelle_untyped")
ALGAL_CALLS = ("alga", "algal_lineage_no_plastid", "plastid_bearing_unplaced")
PAIR_MIN_RANK = "phylum"        # lineage agreement needed to pair by lineage
PAIR_MAX_RANK = "class"         # euk_qc bin lineages stop at class
MAX_LINEAR_UNTYPED_BP = 1_000_000   # larger linear files are not called organelles without a type
GRADED_TIERS = ("HQ", "MQ")         # a tie among candidates is broken only by a single bin of these tiers
# Typing by cyanobacteria- or alphaproteobacteria-like votes (or by Tiara with no type) on a
# circular or deep contig is a fallback with no organelle-specific evidence, and a closed
# bacterial chromosome passes it too. Above these sizes the sequence is a bacterium, not an
# organelle: the largest plastid genome known is about 1.35 Mb (Haematococcus lacustris,
# Bauman et al. 2018, Genome Biol Evol 10:2140), algal mitochondria are far smaller, and the
# smallest free-living cyanobacteria (Prochlorococcus, about 1.65 Mb) and
# alphaproteobacteria (Pelagibacter, about 1.3 Mb) are larger.
MAX_FALLBACK_ORGANELLE_BP = {"plastid": 1_500_000, "mitochondrion": 1_000_000}
FALLBACK_REASONS = ("-like votes", "Tiara organelle (type unknown)")


def _graded(bins: list) -> list:
    return [b for b in bins if b.tier in GRADED_TIERS]


def _others(chosen, bins: list) -> str:
    return ", ".join(f"{b.name} ({b.tier or 'no tier'})" for b in bins if b is not chosen)


@dataclass
class NuclearBin:
    name: str
    tier: str
    alga_call: str
    lineage: Lineage
    depth: float | None


@dataclass
class OrganelleFile:
    name: str
    calls: list                       # ContigCall
    category: str = ""
    lineage: Lineage = EMPTY
    lineage_loci: int = 0
    depth: float | None = None
    paired_bin: str = ""
    pair_basis: str = ""
    candidates: list = field(default_factory=list)
    flags: list = field(default_factory=list)

    @property
    def bp(self) -> int:
        return sum(k.contig.length for k in self.calls)

    def bp_of(self, *cats) -> int:
        return sum(k.contig.length for k in self.calls if k.category in cats)

    @property
    def circular(self) -> bool:
        return any(k.contig.circular for k in self.calls)


def read_bin_summary(path: str | Path) -> list[NuclearBin]:
    """euk_qc run's summary.tsv."""
    out = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r.get("bin"):
                continue
            try:
                depth = float(r.get("nuclear_depth") or "")
            except ValueError:
                depth = None
            out.append(NuclearBin(r["bin"], r.get("tier", ""), r.get("alga_call", ""),
                                  parse_lineage_string(r.get("lineage", "") or ""), depth))
    return out


def _candidates(bins: list[NuclearBin]) -> list[NuclearBin]:
    return [b for b in bins if b.tier != "rejected"]


# --------------------------------------------------------------------------- classify

def classify_file(name, contigs, *, tiara, votes, depths, host_screen, circular_ids,
                  nuclear_depth, params: Params) -> OrganelleFile:
    calls = []
    for c in contigs:
        if c.id in circular_ids:
            c.circular = True
        k = ContigCall(c, "", "", tiara.get(c.id), votes.get(c.id), depths.get(c.id, c.depth),
                       host_screen.get(c.id))
        k.category, k.reason = _classify_one(k, nuclear_depth, params)
        # eukaryote by DIAMOND votes, not by Tiara alone: deep high-copy nuclear repeats
        # (rDNA arrays, satellites) carry no genes and must not become organelles
        if k.category == "eukaryote" and not k.host_conflict and _domain(k.vote, params) == "Eukaryota":
            deep = (k.depth is not None and nuclear_depth
                    and k.depth >= params.organelle_depth_ratio * nuclear_depth)
            if c.circular or deep:
                why = "circular" if c.circular else f"depth {k.depth:.0f}x vs deepest nucleus {nuclear_depth:.0f}x"
                k.reason = f"{why}; genes vote eukaryote but no organelle type (was: {k.reason})"
                k.category = "organelle_untyped"
        calls.append(k)
    f = OrganelleFile(name, calls)
    _drop_oversized_fallback(f)
    by_cat: dict[str, int] = {}
    for k in calls:
        by_cat[k.category] = by_cat.get(k.category, 0) + k.contig.length
    org_bp = sum(v for c, v in by_cat.items() if c in ORGANELLE_TYPES)
    if f.bp and org_bp * 2 > f.bp:
        typed = {c: by_cat.get(c, 0) for c in ("plastid", "mitochondrion")}
        if any(typed.values()):
            f.category = max(("plastid", "mitochondrion"), key=lambda c: typed[c])
            if all(typed.values()):
                f.flags.append(f"holds both plastid ({typed['plastid']:,} bp) and mitochondrion "
                               f"({typed['mitochondrion']:,} bp) contigs")
        elif not f.circular and f.bp > MAX_LINEAR_UNTYPED_BP:
            f.category = "eukaryote"
            f.flags.append(f"deep eukaryote sequence of {f.bp:,} bp: too large for an untyped organelle")
            for k in calls:
                if k.category == "organelle_untyped":
                    k.category, k.reason = "eukaryote", k.reason + "; file too large to be an organelle"
        else:
            f.category = "organelle_untyped"
    elif by_cat:
        f.category = max(sorted(by_cat), key=by_cat.get)
    org = [k for k in calls if k.category in ORGANELLE_TYPES]
    f.depth = weighted_median((k.depth, k.contig.length) for k in org) if org else None
    f.lineage, f.lineage_loci = organelle_lineage(org, params)
    return f


def _is_fallback(k) -> bool:
    return k.category in MAX_FALLBACK_ORGANELLE_BP and any(r in k.reason for r in FALLBACK_REASONS)


def _drop_oversized_fallback(f: OrganelleFile) -> None:
    """A file whose plastid or mitochondrion typed only by the fallback rules adds up to more
    than any such organelle is a bacterium (a closed cyanobacterial or alphaproteobacterial
    chromosome, or pieces of one): those contigs become prokaryote."""
    for kind, cap in MAX_FALLBACK_ORGANELLE_BP.items():
        fb = [k for k in f.calls if k.category == kind and _is_fallback(k)]
        bp = sum(k.contig.length for k in fb)
        if bp <= cap:
            continue
        for k in fb:
            prok = "-like votes" in k.reason
            k.category = "prokaryote" if prok else "unknown"
            k.reason += f"; {bp:,} bp typed {kind} without organelle evidence is too large to be one"
        f.flags.append(f"{bp:,} bp typed {kind} only by bacteria-like votes or Tiara: larger than any "
                       f"{kind} ({cap:,} bp), so not an organelle")


def organelle_lineage(calls, params: Params) -> tuple[Lineage, int]:
    """The consensus of the organelle contigs' eukaryote votes. Plastid and
    mitochondrial genes also hit cyanobacteria and alphaproteobacteria; those
    votes say nothing about which alga the organelle belongs to, so only loci
    whose lineage is eukaryotic count."""
    loci: list[Locus] = []
    for k in calls:
        if k.vote is None:
            continue
        loci.extend(l for l in k.vote.loci if l.lineage.at("domain") == "Eukaryota")
    if len(loci) < params.min_loci_for_call:
        return EMPTY, len(loci)
    return consensus(loci, params.contig_majority), len(loci)


# --------------------------------------------------------------------------- pair

def agreement(a: Lineage, b: Lineage) -> int | None:
    """Index of the deepest rank (up to class) at which a and b both have a name
    and agree; None when they name different taxa at some shared rank, -1 when
    they share no named rank."""
    deepest = -1
    for i in range(RANKS.index(PAIR_MAX_RANK) + 1):
        x, y = a.ranks[i], b.ranks[i]
        if x and y:
            if x != y:
                return None
            deepest = i
    return deepest


def pair_file(f: OrganelleFile, bins: list[NuclearBin]) -> None:
    if f.category not in ORGANELLE_TYPES:
        return
    cands = _candidates(bins)
    if not cands:
        f.pair_basis = "no nuclear bin in the sample"
        return
    min_rank = RANKS.index(PAIR_MIN_RANK)
    informative = any(f.lineage.ranks[i] for i in range(min_rank, len(RANKS)))
    if informative:
        scored = [(agreement(f.lineage, b.lineage), b) for b in cands]
        ok = [(s, b) for s, b in scored if s is not None and s >= min_rank]
        f.candidates = [f"{b.name}:{RANKS[s]}" for s, b in sorted(ok, key=lambda x: (-x[0], x[1].name))]
        if ok:
            best = max(s for s, _ in ok)
            top = [b for s, b in ok if s == best]
            if len(top) == 1:
                b = top[0]
                f.paired_bin, f.pair_basis = b.name, f"lineage agrees to {RANKS[best]}"
                if f.depth is not None and b.depth and f.depth < b.depth:
                    f.flags.append(f"shallower than its nucleus ({f.depth:.0f}x vs {b.depth:.0f}x)")
                return
            graded = _graded(top)
            if len(graded) == 1:
                b = graded[0]
                f.paired_bin = b.name
                f.pair_basis = (f"lineage agrees to {RANKS[best]}; the only {b.tier} bin of "
                                f"{len(top)} that agree")
                f.flags.append(f"lower-tier bins agree as far: {_others(b, top)}")
                if f.depth is not None and b.depth and f.depth < b.depth:
                    f.flags.append(f"shallower than its nucleus ({f.depth:.0f}x vs {b.depth:.0f}x)")
                return
            f.pair_basis = f"ambiguous: {len(top)} bins agree to {RANKS[best]}"
            return
        f.pair_basis = "lineage matches no nuclear bin"
        return
    # no informative lineage: a lone candidate (or the single MQ/HQ one), and only if the organelle is deeper
    if f.category == "organelle_untyped":
        f.pair_basis = ("organelle lineage too shallow to pair" if f.lineage.deepest()
                        else "untyped organelle with no lineage: not paired")
        return
    # a shallow lineage still rules out bins that name a different taxon (a host
    # mitochondrion whose hits stop at k__Metazoa is never paired with an alga)
    cands = [b for b in cands if agreement(f.lineage, b.lineage) is not None]
    if f.category == "plastid":
        pool = [b for b in cands if b.alga_call in ALGAL_CALLS]
        what = "algal bin"
    else:
        pool = cands
        what = "bin"
    f.candidates = [b.name for b in pool]
    graded = _graded(pool)
    if len(pool) == 1:
        b, basis = pool[0], f"only {what} in the sample"
    elif len(graded) == 1:
        b = graded[0]
        basis = f"only {b.tier} {what} of {len(pool)} in the sample"
    else:
        f.pair_basis = (f"no organelle lineage and {len(pool)} candidate {what}s"
                        + (f", {len(graded)} of them MQ or better" if len(pool) > 1 else ""))
        return
    if f.depth is None or not b.depth or f.depth < b.depth:
        f.pair_basis = (f"no organelle lineage; {b.name} ({basis}) is deeper than the organelle"
                        if f.depth is not None and b.depth else
                        f"no organelle lineage and no depth to compare with {b.name}")
        return
    f.paired_bin, f.pair_basis = b.name, f"{basis}, organelle {f.depth / b.depth:.0f}x its depth"
    if len(pool) > 1:
        f.flags.append(f"lower-tier {what}s not ruled out: {_others(b, pool)}")
    if all("-like votes" in k.reason for k in f.calls if k.category in ORGANELLE_TYPES):
        f.flags.append("typed only by cyanobacteria- or alphaproteobacteria-like votes: "
                       "could be a bacterial plasmid or phage; check before trusting the pairing")


# --------------------------------------------------------------------------- whole sample

def evaluate_sample(files: dict, bins: list[NuclearBin], *, tiara=None, votes=None, depths=None,
                    host_screen=None, circular_ids=None, circular_glob: str = "",
                    params: Params | None = None) -> list[OrganelleFile]:
    """files: name -> list of Contig."""
    params = params or Params()
    tiara, votes, depths = tiara or {}, votes or {}, depths or {}
    host_screen, circular_ids = host_screen or {}, set(circular_ids or ())
    depths_known = [b.depth for b in _candidates(bins) if b.depth]
    nuclear_depth = max(depths_known) if depths_known else None
    out = []
    for name, contigs in files.items():
        ids = set(circular_ids)
        if circular_glob and fnmatch.fnmatch(name, circular_glob):
            ids |= {c.id for c in contigs}
        f = classify_file(name, contigs, tiara=tiara, votes=votes, depths=depths, host_screen=host_screen,
                          circular_ids=ids, nuclear_depth=nuclear_depth, params=params)
        pair_file(f, bins)
        out.append(f)
    return out


def paired_by_bin(files: list[OrganelleFile]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for f in files:
        if not f.paired_bin:
            continue
        d = out.setdefault(f.paired_bin, {t: {"bp": 0, "files": [], "circular": False} for t in ORGANELLE_TYPES})
        for t in ORGANELLE_TYPES:
            bp = f.bp_of(t)
            if bp:
                d[t]["bp"] += bp
                d[t]["files"].append(f.name)
                d[t]["circular"] |= any(k.contig.circular for k in f.calls if k.category == t)
    return out


# --------------------------------------------------------------------------- outputs

FILE_COLUMNS = ["file", "kind", "category", "bp", "contigs", "plastid_bp", "mitochondrion_bp",
                "organelle_untyped_bp", "circular", "depth", "lineage", "lineage_loci",
                "paired_bin", "pair_basis", "candidates", "flags"]
PAIRED_COLUMNS = ["bin", "tier", "alga_call", "nuclear_depth",
                  "paired_plastid_bp", "paired_plastid_circular", "paired_plastid_files",
                  "paired_mitochondrion_bp", "paired_mitochondrion_circular", "paired_mitochondrion_files",
                  "paired_untyped_bp", "paired_untyped_files"]


def _fmt(v) -> str:
    if v is None:
        return ""
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, float):
        return f"{v:g}"
    return str(v)


def write_outputs(out: Path, files: list[OrganelleFile], bins: list[NuclearBin], fasta: bool, write_fasta) -> None:
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "organelle_contigs.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("file\tcontig\tlength\tdepth\tcircular\tcategory\treason\ttiara\tdiamond_loci\tlineage\thost_kmers\n")
        for f in files:
            for k in f.calls:
                t = f"{k.tiara.first}/{k.tiara.second}" if k.tiara else ""
                hk = f"{k.host_kmer.host}:{k.host_kmer.hits}/{k.host_kmer.sampled}" if k.host_kmer else ""
                fh.write("\t".join([f.name, k.contig.id, str(k.contig.length), _fmt(k.depth),
                                    str(int(k.contig.circular)), k.category, k.reason, t,
                                    str(k.vote.n_loci if k.vote else 0),
                                    k.vote.lineage.as_string() if k.vote else "", hk]) + "\n")
    with open(out / "organelles.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(FILE_COLUMNS) + "\n")
        for f in files:
            vals = {
                "file": f.name, "kind": "circle" if f.circular else "fragment", "category": f.category,
                "bp": f.bp, "contigs": len(f.calls), "plastid_bp": f.bp_of("plastid"),
                "mitochondrion_bp": f.bp_of("mitochondrion"),
                "organelle_untyped_bp": f.bp_of("organelle_untyped"),
                "circular": f.circular, "depth": f.depth, "lineage": f.lineage.as_string(),
                "lineage_loci": f.lineage_loci, "paired_bin": f.paired_bin, "pair_basis": f.pair_basis,
                "candidates": ",".join(f.candidates), "flags": " | ".join(f.flags),
            }
            fh.write("\t".join(_fmt(vals[c]).replace("\t", " ") for c in FILE_COLUMNS) + "\n")
    paired = paired_by_bin(files)
    with open(out / "paired.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(PAIRED_COLUMNS) + "\n")
        for b in bins:
            d = paired.get(b.name)
            if d is None:
                d = {t: {"bp": 0, "files": [], "circular": False} for t in ORGANELLE_TYPES}
            vals = {
                "bin": b.name, "tier": b.tier, "alga_call": b.alga_call, "nuclear_depth": b.depth,
                "paired_plastid_bp": d["plastid"]["bp"], "paired_plastid_circular": d["plastid"]["circular"],
                "paired_plastid_files": ",".join(d["plastid"]["files"]),
                "paired_mitochondrion_bp": d["mitochondrion"]["bp"],
                "paired_mitochondrion_circular": d["mitochondrion"]["circular"],
                "paired_mitochondrion_files": ",".join(d["mitochondrion"]["files"]),
                "paired_untyped_bp": d["organelle_untyped"]["bp"],
                "paired_untyped_files": ",".join(d["organelle_untyped"]["files"]),
            }
            fh.write("\t".join(_fmt(vals[c]) for c in PAIRED_COLUMNS) + "\n")
    # a rerun into the same folder must not leave a FASTA from the last run behind
    for suffix in ("paired_plastid", "paired_mitochondrion", "paired_untyped"):
        for stale in out.glob(f"*.{suffix}.fa"):
            stale.unlink(missing_ok=True)
    for t in ORGANELLE_TYPES:
        (out / f"unpaired.{t}.fa").unlink(missing_ok=True)
    if not fasta:
        return
    groups: dict[str, list] = {}
    for f in files:
        for t in ORGANELLE_TYPES:
            cs = [k.contig for k in f.calls if k.category == t]
            if not cs:
                continue
            if f.paired_bin:
                label = "untyped" if t == "organelle_untyped" else t
                groups.setdefault(f"{f.paired_bin}.paired_{label}.fa", []).extend(cs)
            else:
                groups.setdefault(f"unpaired.{t}.fa", []).extend(cs)
    for fname, cs in groups.items():
        write_fasta(out / fname, cs)
