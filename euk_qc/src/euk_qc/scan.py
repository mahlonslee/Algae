"""`euk-qc scan-markers`: completeness markers for every bin, with the Windows scanner.

Runs the ported bm-scg-m4 scanner (`bm-scg scan`) over all bins at once with one or more
BUSCO odb12 lineage sets, optionally confirms each hit with real HMMER (pyhmmer), and
writes one BUSCO-style table per bin, `<out>/<bin>.tsv`, that `euk-qc run --markers <out>`
reads with the default `--markers-format busco`. Every marker of the set is in the table
(Missing rows included), so no separate marker list is needed.

With several lineage sets, each bin is graded with the set that finds the largest share
of its markers, as BUSCO's automatic lineage choice does; `<out>/lineages.tsv` records
the choice and the score under every set.

A lineage set is a BUSCO lineage folder: `hmms/*.hmm` plus `scores_cutoff`. If the folder
holds `bacteria_blind.txt` (the kept list made by the solver work, package 1b), only those
markers are used, so markers that also fit bacteria or organelles cannot inflate a score;
`--all-markers` turns that off.
"""

from __future__ import annotations

import csv
import gzip
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path

from .readers import read_fasta

KEPT_LIST = "bacteria_blind.txt"
TABLE_HEADER = "# Busco id\tStatus\tSequence\tGene Start\tGene End\tScore"


# --------------------------------------------------------------------------- lineage sets

@dataclass
class Profile:
    name: str
    acc: str
    path: Path
    cutoff: float | None


@dataclass
class Lineage:
    name: str
    folder: Path
    hmms: Path
    profiles: dict[str, Profile] = field(default_factory=dict)   # marker id (HMM NAME) -> profile
    kept_list: Path | None = None

    @property
    def markers(self) -> list[str]:
        return sorted(self.profiles)


def _open_bytes(path: Path):
    return gzip.open(path, "rb") if path.name.endswith(".gz") else open(path, "rb")


def _profile_headers(path: Path):
    """(NAME, ACC) of every profile in one HMMER3 file."""
    name, acc = None, ""
    with _open_bytes(path) as fh:
        for raw in fh:
            line = raw.decode("ascii", "replace")
            if line.startswith("NAME"):
                name, acc = line.split(None, 1)[1].strip(), ""
            elif line.startswith("ACC"):
                acc = line.split(None, 1)[1].strip()
            elif line.startswith("//") and name is not None:
                yield name, acc
                name, acc = None, ""


def _read_cutoffs(path: Path) -> dict[str, float]:
    out = {}
    if path.is_file():
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                parts = line.split()
                if len(parts) >= 2:
                    try:
                        out[parts[0]] = float(parts[1])
                    except ValueError:
                        pass
    return out


def load_lineage(folder: str | Path, use_kept_list: bool = True) -> Lineage:
    """A BUSCO lineage folder (or its hmms folder) -> its profiles, as the scanner loads them."""
    folder = Path(folder)
    hmms = folder / "hmms" if (folder / "hmms").is_dir() else folder
    if not hmms.is_dir():
        raise SystemExit(f"lineage set not found: {folder}")
    root = hmms.parent
    # The scanner reads its cutoffs from the folder above hmms, so this must agree with it.
    cutoffs = _read_cutoffs(root / "scores_cutoff")
    if not cutoffs:
        print(f"warning: no scores_cutoff beside {hmms}; the scanner will use the profiles' own "
              "thresholds and HMMER rescoring cannot apply BUSCO cut-offs", file=sys.stderr)
    lin = Lineage(name=root.name, folder=root, hmms=hmms)
    files = sorted(p for p in hmms.iterdir()
                   if p.is_file() and (p.name.endswith(".hmm") or p.name.endswith(".hmm.gz")))
    if not files:
        raise SystemExit(f"no .hmm files in {hmms}")
    for p in files:
        stem = p.name[:-7] if p.name.endswith(".hmm.gz") else p.name[:-4]
        for name, acc in _profile_headers(p):
            cut = cutoffs.get(name, cutoffs.get(acc, cutoffs.get(stem)))
            lin.profiles[name] = Profile(name, acc, p, cut)
    kept = root / KEPT_LIST
    if use_kept_list and kept.is_file():
        listed = kept.read_text(encoding="utf-8").split()
        # Same matching as the scanner's list filter: each listed id also counts without its
        # version, and a profile matches by name, accession or accession without version.
        keep = set(listed) | {x.split(".")[0] for x in listed}
        lin.profiles = {m: p for m, p in lin.profiles.items()
                        if m in keep or (p.acc or m) in keep or (p.acc or m).split(".")[0] in keep}
        lin.kept_list = kept
        if not lin.profiles:
            raise SystemExit(f"{kept} keeps none of the markers in {hmms}")
    return lin


# --------------------------------------------------------------------------- scanner

def find_scanner(given: str | None) -> str:
    exe = given or os.environ.get("BM_BM_SCG_M4") or shutil.which("bm-scg") or shutil.which("bm-scg.exe")
    if not exe:
        raise SystemExit("bm-scg scanner not found: pass --scanner, or set BM_BM_SCG_M4 "
                         "(the [env] entry in pilot.toml), or put bm-scg on PATH")
    # The scanner runs from the lineage folder, so a relative path must be made absolute here.
    if Path(exe).is_file() or os.sep in exe or (os.altsep and os.altsep in exe):
        return str(Path(exe).resolve())
    return shutil.which(exe) or exe


def _bank_spec(lin: Lineage, cwd: Path) -> tuple[str, bool]:
    """The --bank argument, written relative to cwd.

    The scanner splits the spec at its first two colons, so an absolute Windows path
    (C:\\...) would be cut at the drive letter. The scanner is therefore run from the
    lineage folder and given relative paths. -> (spec, kept list passed to the scanner)."""
    spec = f"euk:{os.path.relpath(lin.hmms, cwd)}"
    if lin.kept_list is not None:
        try:
            return spec + ":" + os.path.relpath(lin.kept_list, cwd), True
        except ValueError:
            return spec, False
    return spec, False


def run_scanner(exe: str, fasta: Path, lin: Lineage, out_tsv: Path, threads: int, min_len: int,
                emit_aa: Path | None, log) -> bool:
    """-> True if the proteins were emitted (the scanner build supports --emit-aa)."""
    cwd = lin.folder
    spec, _ = _bank_spec(lin, cwd)
    # A .py scanner (a stand-in) is run with this Python, so it works on Windows too.
    pre = [sys.executable, exe] if exe.endswith(".py") else [exe]
    cmd = pre + ["scan", "--fasta", str(fasta.resolve()), "--out", str(out_tsv.resolve()),
           "--threads", str(threads), "--min-len", str(min_len), "--bank", spec]
    if emit_aa is not None:
        res = _call(cmd + ["--emit-aa", str(emit_aa.resolve())], cwd, log)
        if res.returncode == 0:
            return True
        if "unknown scan arg: --emit-aa" not in (res.stderr or ""):
            raise SystemExit(f"bm-scg scan failed (exit {res.returncode}): {(res.stderr or '')[-800:]}")
        log("warning: this bm-scg build has no --emit-aa, so hits are not confirmed with HMMER")
    res = _call(cmd, cwd, log)
    if res.returncode != 0:
        raise SystemExit(f"bm-scg scan failed (exit {res.returncode}): {(res.stderr or '')[-800:]}")
    return False


def _call(cmd, cwd, log):
    log("running: " + " ".join(cmd))
    res = subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True)
    if res.stderr:
        for line in res.stderr.splitlines()[-5:]:
            log("  bm-scg: " + line)
    return res


def read_scanner_hits(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for i, r in enumerate(rows):
        r["row"] = i
    return rows


# --------------------------------------------------------------------------- HMMER rescoring

def pyhmmer_available() -> bool:
    try:
        import pyhmmer  # noqa: F401
    except ImportError:
        return False
    return True


def read_emitted(path: Path) -> dict[int, str]:
    """--emit-aa FASTA: one protein per hit, named by the hit's row in the hits table."""
    out: dict[int, list[str]] = {}
    cur = None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                try:
                    cur = int(line[1:].split()[0])
                except (ValueError, IndexError):
                    cur = None
                if cur is not None:
                    out[cur] = []
            elif cur is not None:
                out[cur].append(line)
    return {k: "".join(v) for k, v in out.items()}


_AMINO = set("ACDEFGHIKLMNPQRSTVWYBJZOUX")


HMMER_TARGET_LIMIT = 100_000    # pyhmmer: "sequence length over comparison pipeline limit"


def _clean_protein(seq: str) -> str:
    seq = seq.upper().rstrip("*")
    return "".join(ch if ch in _AMINO else "X" for ch in seq)


def rescore(rows: list[dict], proteins: dict[int, str], lin: Lineage, threads: int) -> tuple[list[dict], dict]:
    """Keep the hits whose protein real HMMER scores at or above the BUSCO cut-off.

    A hit with no emitted protein, or a marker with no cut-off, keeps the scanner's call."""
    import pyhmmer

    alphabet = pyhmmer.easel.Alphabet.amino()
    by_marker: dict[str, list[dict]] = {}
    for r in rows:
        by_marker.setdefault(r["name"], []).append(r)
    kept, stats = [], {"confirmed": 0, "rejected": 0, "unchecked": 0, "unreadable": []}
    for marker, mrows in sorted(by_marker.items()):
        prof = lin.profiles.get(marker)
        # HMMER refuses targets over 100,000 residues; such a hit (a scanner region run long) keeps the
        # scanner's call, like a hit with no emitted protein
        todo = [r for r in mrows if proteins.get(r["row"]) and len(proteins[r["row"]]) < HMMER_TARGET_LIMIT]
        if prof is None or prof.cutoff is None or not todo:
            kept.extend(mrows)
            stats["unchecked"] += len(mrows)
            continue
        hmm = _load_hmm(prof)
        if hmm is None:
            kept.extend(mrows)
            stats["unchecked"] += len(mrows)
            stats["unreadable"].append(marker)
            continue
        checked = {id(r) for r in todo}
        kept.extend(r for r in mrows if id(r) not in checked)
        stats["unchecked"] += len(mrows) - len(todo)
        seqs = [_text_sequence(pyhmmer, str(r["row"]), _clean_protein(proteins[r["row"]])).digitize(alphabet)
                for r in todo]
        block = pyhmmer.easel.DigitalSequenceBlock(alphabet, seqs)
        best: dict[int, float] = {}
        for hits in pyhmmer.hmmsearch([hmm], block, cpus=max(1, threads), E=1e9, domE=1e9):
            for hit in hits:
                nm = hit.name.decode() if isinstance(hit.name, bytes) else str(hit.name)
                best[int(nm)] = max(best.get(int(nm), float("-inf")), hit.score)
        for r in todo:
            if best.get(r["row"], float("-inf")) >= prof.cutoff:
                r["bitscore"] = best[r["row"]]      # the table then shows HMMER's score
                kept.append(r)
                stats["confirmed"] += 1
            else:
                stats["rejected"] += 1
    kept.sort(key=lambda r: r["row"])
    return kept, stats


def _text_sequence(pyhmmer, name: str, seq: str):
    try:
        return pyhmmer.easel.TextSequence(name=name, sequence=seq)       # pyhmmer 0.11 and later
    except TypeError:
        return pyhmmer.easel.TextSequence(name=name.encode(), sequence=seq)


def _load_hmm(prof: Profile):
    """The profile as pyhmmer reads it, or None if pyhmmer cannot read the file."""
    import pyhmmer

    try:
        with _open_bytes(prof.path) as fh, pyhmmer.plan7.HMMFile(fh) as hf:
            for hmm in hf:
                nm = hmm.name.decode() if isinstance(hmm.name, bytes) else str(hmm.name)
                if nm == prof.name:
                    return hmm
    except (ValueError, EOFError, OSError):
        return None
    return None


# --------------------------------------------------------------------------- tables

def bin_tables(rows: list[dict], key_to_contig: dict[str, tuple[int, str]], n_bins: int,
               lin: Lineage) -> list[dict[str, list[tuple[str, int, int, float]]]]:
    """Scanner rows -> per bin: marker -> [(contig, start, end, score)]."""
    out: list[dict[str, list]] = [dict() for _ in range(n_bins)]
    for r in rows:
        m = r["name"]
        if m not in lin.profiles:
            continue   # a profile left out by the kept list (when the scanner could not filter)
        key = r["contig"].split()[0] if r.get("contig") else ""
        if key not in key_to_contig:
            continue
        b, contig = key_to_contig[key]
        out[b].setdefault(m, []).append((contig, int(float(r["dna_start"])), int(float(r["dna_end"])),
                                         float(r.get("bitscore") or 0.0)))
    return out


def write_table(path: Path, lin: Lineage, hits: dict[str, list]) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"# BUSCO-style table written by euk_qc scan-markers (bm-scg-m4), lineage {lin.name}, "
                 f"{len(lin.profiles)} markers\n")
        fh.write(TABLE_HEADER + "\n")
        for m in lin.markers:
            copies = hits.get(m, [])
            if not copies:
                fh.write(f"{m}\tMissing\n")
                continue
            status = "Complete" if len(copies) == 1 else "Duplicated"
            for contig, start, end, score in sorted(copies, key=lambda c: -c[3]):
                fh.write(f"{m}\t{status}\t{contig}\t{start}\t{end}\t{score:.1f}\n")


def completeness(hits: dict[str, list], lin: Lineage) -> float:
    return 100.0 * sum(1 for m in lin.profiles if hits.get(m)) / max(1, len(lin.profiles))


# --------------------------------------------------------------------------- command

def add_parser(sub) -> None:
    s = sub.add_parser("scan-markers", help="completeness marker tables for bins, with the bm-scg-m4 scanner",
                       description=__doc__)
    s.add_argument("--bins", nargs="+", required=True, help="bin FASTA files or folders of them")
    s.add_argument("--lineage", nargs="+", required=True,
                   help="BUSCO odb12 lineage folder(s) (hmms/ + scores_cutoff); with several, each bin "
                        "is graded with the set that finds most of its markers")
    s.add_argument("--out", required=True, help="output folder: <bin>.tsv per bin, lineages.tsv")
    s.add_argument("--scanner", help="bm-scg executable (default: $BM_BM_SCG_M4, then bm-scg on PATH)")
    s.add_argument("--threads", type=int, default=4)
    s.add_argument("--min-len", type=int, default=500, help="contigs shorter than this are not scanned")
    s.add_argument("--rescore", choices=["auto", "on", "off"], default="auto",
                   help="confirm hits with real HMMER (pyhmmer) at the BUSCO cut-off; auto = when pyhmmer "
                        "is installed and the scanner supports --emit-aa")
    s.add_argument("--all-markers", action="store_true",
                   help=f"ignore {KEPT_LIST} in the lineage folder and grade with every marker")
    s.add_argument("--keep-work", action="store_true", help="keep the combined FASTA and raw scanner output")


def cmd_scan_markers(args) -> int:
    from .cli import _bin_name, find_bins

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    log_fh = open(out / "scan_markers.log", "a", encoding="utf-8")

    def log(msg: str) -> None:
        print(msg, file=sys.stderr, flush=True)
        log_fh.write(msg + "\n")
        log_fh.flush()

    try:
        return _scan(args, out, log, _bin_name, find_bins)
    finally:
        log_fh.close()


def _scan(args, out: Path, log, _bin_name, find_bins) -> int:
    bins = find_bins(args.bins)
    names = [_bin_name(p) for p in bins]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        log(f"bin names occur more than once: {', '.join(dup)}")
        return 2
    reserved = {"lineages", "scan_markers"}
    if reserved & set(names):
        log(f"a bin may not be named {' or '.join(sorted(reserved & set(names)))}: that file name is "
            "used for this command's own output")
        return 2
    lineages = [load_lineage(p, use_kept_list=not args.all_markers) for p in args.lineage]
    if len({lin.name for lin in lineages}) != len(lineages):
        log("two lineage folders have the same name; give each a distinct folder name")
        return 2
    kept = [lin.name for lin in lineages if lin.kept_list]
    if kept and len(kept) < len(lineages):
        # Each bin keeps the set with the highest score, so the scores must be alike: a set
        # graded with all its markers is not filtered for markers that also fit bacteria.
        log(f"warning: {', '.join(kept)} use a {KEPT_LIST} kept list but "
            f"{', '.join(lin.name for lin in lineages if not lin.kept_list)} do not; their scores are "
            "not filtered the same way. Give every set a kept list, or use --all-markers")
    exe = find_scanner(args.scanner)
    want_rescore = args.rescore != "off"
    if want_rescore and not pyhmmer_available():
        if args.rescore == "on":
            log("--rescore on needs pyhmmer (pip install pyhmmer)")
            return 2
        log("warning: pyhmmer is not installed, so hits are not confirmed with HMMER")
        want_rescore = False

    work = out / "work"
    work.mkdir(exist_ok=True)
    fasta = work / "all_bins.fa"
    key_to_contig: dict[str, tuple[int, str]] = {}
    total_bp = 0
    with open(fasta, "w", encoding="ascii", newline="\n") as fh:
        for b, path in enumerate(bins):
            for n, c in enumerate(read_fasta(path)):
                # Short, unique names: contig ids may repeat across bins, and the scanner keeps
                # only the first word of a header.
                key = f"b{b}_{n}"
                key_to_contig[key] = (b, c.id)
                fh.write(f">{key}\n{c.seq}\n")
                total_bp += c.length
    log(f"{len(bins)} bins, {len(key_to_contig)} contigs, {total_bp / 1e6:.1f} Mb; "
        f"lineage sets: {', '.join(f'{lin.name} ({len(lin.profiles)})' for lin in lineages)}")

    per_lineage = []
    for lin in lineages:
        hits_tsv = work / f"{lin.name}.hits.tsv"
        aa = work / f"{lin.name}.faa" if want_rescore else None
        emitted = run_scanner(exe, fasta, lin, hits_tsv, args.threads, args.min_len, aa, log)
        if args.rescore == "on" and not emitted:
            log("--rescore on, but this bm-scg build cannot emit proteins (--emit-aa)")
            return 2
        rows = read_scanner_hits(hits_tsv)
        n_raw = len(rows)
        if emitted:
            rows, st = rescore(rows, read_emitted(aa), lin, args.threads)
            log(f"{lin.name}: {n_raw} scanner hits; HMMER confirmed {st['confirmed']}, rejected "
                f"{st['rejected']}, left unchecked {st['unchecked']}")
            if st["unreadable"]:
                log(f"warning: pyhmmer could not read {len(st['unreadable'])} profile(s) of {lin.name} "
                    f"(for example {st['unreadable'][0]}); their hits were kept unconfirmed")
        else:
            log(f"{lin.name}: {n_raw} scanner hits (not confirmed with HMMER)")
        per_lineage.append(bin_tables(rows, key_to_contig, len(bins), lin))

    with open(out / "lineages.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("bin\tlineage\tcompleteness\t" + "\t".join(f"C_{lin.name}" for lin in lineages) + "\n")
        for b, name in enumerate(names):
            scores = [completeness(per_lineage[i][b], lin) for i, lin in enumerate(lineages)]
            best = max(range(len(lineages)), key=lambda i: (scores[i], -i))
            write_table(out / f"{name}.tsv", lineages[best], per_lineage[best][b])
            fh.write(f"{name}\t{lineages[best].name}\t{scores[best]:.2f}\t"
                     + "\t".join(f"{s:.2f}" for s in scores) + "\n")
            log(f"{name}: {lineages[best].name} C={scores[best]:.1f}%")
    if not args.keep_work:
        shutil.rmtree(work, ignore_errors=True)
    return 0
