"""Lineage BUSCO markers of whole bins (eukaryotes), split into a join half and a reporting half.

The half that guides joins is never used to grade a bin: completeness reports must use ``report_half``."""
from __future__ import annotations

import csv
import hashlib
import shutil
import subprocess
import tempfile
from collections import Counter
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

from ._compat import resolve_asset


def in_join_half(marker: str) -> bool:
    return hashlib.sha256(marker.encode("ascii")).digest()[0] % 2 == 0


def cutoffs(busco_dir: Path, min_cutoff: float = 0.0) -> Dict[str, float]:
    """marker -> official cutoff, without the markers whose cutoff is under min_cutoff bits (too weak to mean anything;
    meant for the universal eukaryota set, where 20 drops 5 of 125)."""
    with open(Path(busco_dir) / "scores_cutoff") as fh:
        cut = {ln.split()[0].split("at")[0]: float(ln.split()[1]) for ln in fh if ln.strip()}
    return {m: c for m, c in cut.items() if c >= min_cutoff}


def marker_ids(busco_dir: Path, min_cutoff: float = 0.0) -> List[str]:
    return sorted(cutoffs(busco_dir, min_cutoff))


BACTERIA_BLIND = "bacteria_blind.txt"        # kept list beside a set: no hit in bacteria, archaea, plastids, mitochondria


def kept_markers(busco_dir: Path, min_cutoff: float = 0.0) -> List[str]:
    """marker_ids without those that also fit prokaryote or organelle proteins (tools/algae/bacteria_blind.py); all of
    them when the set has no kept list."""
    ids, p = marker_ids(busco_dir, min_cutoff), Path(busco_dir) / BACTERIA_BLIND
    if not p.is_file():
        return ids
    keep = set(p.read_text().split())
    return [m for m in ids if m in keep]


def rescore(rows: List[dict], aa_fasta: Path, busco_dir: Path, *, min_cutoff: float = 0.0) -> List[dict]:
    """The rows whose protein reaches the official cutoff under real HMMER, with its score (needs pyhmmer)."""
    if not Path(aa_fasta).stat().st_size:
        return []
    import pyhmmer
    abc = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.easel.SequenceFile(str(aa_fasta), digital=True, alphabet=abc, format="fasta") as fh:
        seqs = {int(s.name): s for s in fh}
    cut = cutoffs(busco_dir, min_cutoff)
    want: Dict[str, List[int]] = {}
    for i, r in enumerate(rows):
        if i in seqs and r["name"] in cut:
            want.setdefault(r["name"], []).append(i)
    files = _profile_files(busco_dir)
    pli = pyhmmer.plan7.Pipeline(abc, E=1e9, domE=1e9, Z=1e6)
    keep: Dict[int, float] = {}
    for m, ids in want.items():
        with pyhmmer.plan7.HMMFile(files[m]) as fh:
            hmm = fh.read()
        pli.clear()
        for h in pli.search_hmm(hmm, pyhmmer.easel.DigitalSequenceBlock(abc, [seqs[i] for i in ids])):
            if h.score >= cut[m]:
                keep[int(h.name)] = h.score
    return [{**rows[i], "bitscore": keep[i]} for i in sorted(keep)]


MIN_INLOOP_BITS = 20.0                       # the 5 universal markers under it match random sequence


def inloop_markers(busco_dir: str) -> List[str]:
    """Markers of the universal set the solver may use, sorted: cutoff >= MIN_INLOOP_BITS, in the kept list if there is one."""
    if not (Path(busco_dir) / BACTERIA_BLIND).is_file():
        print(f"[euk_markers] no {BACTERIA_BLIND} in {busco_dir}: some markers may also hit bacteria", flush=True)
    return kept_markers(Path(busco_dir), MIN_INLOOP_BITS)


def _profile_files(busco_dir: Path) -> Dict[str, Path]:
    return {p.stem.split("at")[0]: p for p in sorted((Path(busco_dir) / "hmms").glob("*.hmm"))}


def inloop_sha256(busco_dir: str) -> str:
    """Hash of everything the in-loop eukaryote hits depend on: this file, marker names, cutoffs, profiles."""
    cut, files = cutoffs(Path(busco_dir)), _profile_files(Path(busco_dir))
    h = hashlib.sha256(Path(__file__).read_bytes())
    for m in inloop_markers(busco_dir):
        h.update(f"{m} {cut[m]}\n".encode() + files[m].read_bytes())
    return h.hexdigest()


def rescored_hits(hits_tsv: Path, aa_fasta: Path, busco_dir: Path) -> List[dict]:
    """Eukaryote hits of a scan that real HMMER confirms -> [{contig, dna_start, dna_end, m, bitscore, cov}].  cov is 1.0:
    a hit that passed BUSCO's cutoff is a whole gene, however much of the profile its protein covers (review
    revision 7; _project_hits still shares it over the unitigs it spans)."""
    with open(hits_tsv, newline="") as fh:
        rows = [{**r, "row": i} for i, r in enumerate(csv.DictReader(fh, delimiter="\t"))]
    return [{"contig": int(r["contig"]), "dna_start": int(r["dna_start"]), "dna_end": int(r["dna_end"]), "m": r["name"],
             "bitscore": r["bitscore"], "cov": 1.0}
            for r in rescore(rows, aa_fasta, busco_dir)]


def scan_bins(contigs: Dict[str, Sequence], busco_dir: Path, *, threads: int = 8) -> Dict[str, Counter]:
    """bin -> Counter(kept marker -> hits) at the official cutoffs; contigs: bin -> [(piece, circular, sequence)]."""
    names, keep = list(contigs), set(kept_markers(busco_dir))
    out = {b: Counter() for b in names}
    td = Path(tempfile.mkdtemp(prefix="bm_euk_"))
    try:
        with open(td / "bins.fa", "w", newline="\n") as fh:
            for i, b in enumerate(names):
                for j, c in enumerate(contigs[b]):
                    fh.write(f">{i}:{j}\n{c[2]}\n")
        pr = subprocess.run([str(resolve_asset("bm_scg_m4").path), "scan", "--fasta", str(td / "bins.fa"), "--out",
                             str(td / "hits.tsv"), "--threads", str(threads), "--min-len", "200",
                             "--bank", f"euk:{Path(busco_dir) / 'hmms'}"], capture_output=True, text=True)
        if pr.returncode != 0:
            raise RuntimeError(f"bm-scg scan failed: {pr.stderr[-800:]}")
        with open(td / "hits.tsv", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["name"] in keep:
                    out[names[int(r["contig"].split(":")[0])]][r["name"]] += 1
    finally:
        shutil.rmtree(td, ignore_errors=True)
    return out


def lineage_markers(contigs: Dict[str, Sequence], busco_dirs: Sequence[str], *, host_bp: float, min_bp: float,
                    min_universal: int = 20, seed_bp: float = 0.0, seed_min_universal: int = 8
                    ) -> Tuple[Dict[str, str], Dict[str, Dict[str, Counter]], Dict[str, int]]:
    """busco_dirs: the universal set first, then the algal lineage sets.
    -> (host bin -> lineage set, set -> bin -> join-half Counter, set -> join-half size).  A host is a bin of host_bp
    or more with min_universal universal markers; its lineage set is the one with the most markers in it.
    seed_bp > 0 (euk_join seed hosts): bins from seed_bp up to host_bp with seed_min_universal universal markers are
    host candidates too, so euk_join can pick a seed among them."""
    bp = {b: sum(len(c[2]) for c in cs) for b, cs in contigs.items()}
    floor = min(host_bp, seed_bp) if seed_bp > 0 else host_bp
    big = {b: cs for b, cs in contigs.items() if bp[b] >= floor}
    if not big or len(busco_dirs) < 2:
        return {}, {}, {}
    uni = scan_bins(big, Path(busco_dirs[0]))
    hosts = [b for b in big if len(uni[b]) >= (min_universal if bp[b] >= host_bp else seed_min_universal)]
    if not hosts:
        return {}, {}, {}
    cand = {b: cs for b, cs in contigs.items() if bp[b] >= min_bp}
    full = {str(d): scan_bins(cand, Path(d)) for d in busco_dirs[1:]}
    pick = {b: max(full, key=lambda d: len(full[d][b])) for b in hosts}
    used = sorted(set(pick.values()))
    half = {d: {b: Counter({m: n for m, n in c.items() if in_join_half(m)}) for b, c in full[d].items()} for d in used}
    return pick, half, {d: sum(map(in_join_half, kept_markers(Path(d)))) for d in used}
