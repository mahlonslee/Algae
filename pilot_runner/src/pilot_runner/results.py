"""The pilot results report: one row per bin, one row per sample, and a roll-up.

Reads what the runner archived for each job (``<data>/results/<job>/``):

* ``qc/euk_qc/summary.tsv``: the eukaryote check (PR 1), one row per bin.
* ``placement/bins.tsv``, ``placements.tsv``, ``loci.tsv``: marker naming,
  novelty and tree placement (PR 3).

and the runner's state files for status, failures and hours. A job that failed
after its QC or placement step still has those results in scratch; they are
used when nothing was archived.

Novelty calls are re-derived from each marker's best identity with the
thresholds named in ``[report] novelty_thresholds`` (a JSON file), so newly
calibrated cut-offs apply to finished jobs without placing them again. With no
file set, the cut-offs placement itself used (each reference set's meta.json) are
applied again; markers without readable references keep the recorded calls.

Writes, to ``[report] out`` (default ``<data>/report``):

* ``pilot_bins.tsv``     one row per bin that was checked or placed
* ``pilot_samples.tsv``  one row per job
* ``pilot_report.md`` and ``pilot_report.html``  the roll-up, readable as is
* ``pilot_report.json``  everything above, for scripts
* ``pilot_dashboard.html``  charts of the same data (quality, novelty, tree
  placement, yield), one file with the data inside, works offline

Pure standard library, so it runs anywhere the runner runs.
"""

from __future__ import annotations

import csv
import fnmatch
import html
import importlib
import os
import sys
import io
import json
import logging
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

from .config import Config, ConfigError
from .dashboard import render_dashboard
from .sightings import write_all as sightings_all
from .controls import CHECK_COLUMNS, check_controls, genus_names, load_controls
from .state import STAGES, StateStore, now
from .system import atomic_write_text

log = logging.getLogger("pilot_runner")

# --------------------------------------------------------------------------- novelty

SCORED_RANKS = ("species", "genus", "family", "order", "class")
NOVELTY_BY_DEEPEST_RANK = {
    "species": "known_species",
    "genus": "new_species_candidate",
    "family": "new_genus_candidate",
    "order": "new_family_candidate",
    "class": "new_order_candidate",
    None: "new_class_or_deeper",
}
NOVELTY_ORDER = list(NOVELTY_BY_DEEPEST_RANK.values())
MARKERS = ("18S", "16S_plastid", "rbcL")
PLASTID_MARKERS = ("rbcL", "16S_plastid")   # rbcL first: the pipeline prefers it for the plastid call
TIER_ORDER = ["HQ", "MQ", "LQ", "unscored", "rejected"]

# The provisional defaults of algae_markers (taxonomy.DEFAULT_THRESHOLDS), shown in
# the report when no calibrated file is given. Calls then come from placement time.
PROVISIONAL = {
    "18S": {"species": 99.0, "genus": 97.0, "family": 95.0, "order": 92.0, "class": 88.0},
    "16S_plastid": {"species": 99.5, "genus": 98.0, "family": 96.0, "order": 93.0, "class": 90.0},
    "rbcL": {"species": 98.5, "genus": 95.0, "family": 90.0, "order": 87.0, "class": 83.0},
}


def _markers_taxonomy(cfg: Config | None = None):
    """algae_markers.taxonomy, from [paths] markers_src or an installed package; None if absent.

    The novelty rules (thresholds file format, algal groups, defaults) live there, so the
    report never drifts from what the placement step does."""
    src = cfg.path("markers_src") if cfg is not None else None
    had = {k for k in sys.modules if k == "algae_markers" or k.startswith("algae_markers.")}
    added = bool(src) and str(src) not in sys.path
    if added:
        sys.path.insert(0, str(src))
    try:
        return importlib.import_module("algae_markers.taxonomy")
    except Exception:  # missing, or a half-edited copy that does not import
        for k in [k for k in sys.modules if (k == "algae_markers" or k.startswith("algae_markers."))
                  and k not in had]:
            del sys.modules[k]   # do not leave a half-imported package behind
        return None
    finally:
        if added:
            try:
                sys.path.remove(str(src))
            except ValueError:
                pass


def _follows_defaults(tax, meta: dict) -> bool:
    """Whether a reference set's meta.json means "the package defaults", as
    algae_markers' RefSet.load decides it. An older algae_markers without
    follows_package_defaults treats a missing thresholds_source as defaults."""
    fn = getattr(tax, "follows_package_defaults", None)
    if fn is not None:
        return fn(meta)
    return meta.get("thresholds_source", "package_default") == "package_default"


@dataclass
class NoveltyRules:
    """Per-marker identity cut-offs, optionally per algal group.

    source: the thresholds file, "algae_markers defaults", or "" (keep the calls recorded
    at placement time, used only when algae_markers cannot be imported)."""

    source: str = ""
    default: dict = field(default_factory=dict)       # marker -> Thresholds
    by_group: dict = field(default_factory=dict)      # marker -> {group: Thresholds}
    tax: object = None
    placement_time: bool = False                      # the cut-offs placement used (from meta.json)
    needs_genome: bool = True                         # [report] novelty_needs_genome
    mix_caps_hq: bool = False                         # [report] mix_caps_hq

    @classmethod
    def load(cls, path: Path | str | None, tax, refs: Path | str | None = None) -> "NoveltyRules":
        if tax is None:
            if path:
                raise ConfigError("novelty thresholds: algae_markers cannot be imported; set [paths] "
                                  "markers_src so the report can read the thresholds file")
            return cls()
        if not path:
            return cls.from_refs(refs, tax)
        p = Path(path)
        try:
            data = json.loads(p.read_text(encoding="utf-8-sig"))
        except OSError as exc:
            raise ConfigError(f"novelty thresholds: cannot read {p}: {exc}") from None
        except ValueError as exc:
            raise ConfigError(f"novelty thresholds: {p} is not valid JSON: {exc}") from None
        if not isinstance(data, dict):
            raise ConfigError(f"novelty thresholds: {p} must hold a JSON object keyed by marker")
        if not any(m in data for m in MARKERS) and all(r in data for r in SCORED_RANKS):
            raise ConfigError(f"novelty thresholds: {p} has one set of cut-offs with no marker name; the "
                              f"report needs them keyed by marker ({', '.join(MARKERS)}), as calibrate writes")
        rules = cls(str(p), tax=tax)
        for marker in MARKERS:
            d = data.get(marker)
            if d is not None and not isinstance(d, dict):
                raise ConfigError(f"novelty thresholds {marker} in {p}: expected an object of rank cut-offs")
            if d is None:
                rules.default[marker] = tax.DEFAULT_THRESHOLDS[marker]
                rules.by_group[marker] = dict(getattr(tax, "DEFAULT_GROUP_THRESHOLDS", {}).get(marker, {}))
                continue
            if d.get("by_group") and not hasattr(tax, "thresholds_from_dict"):
                raise ConfigError(f"novelty thresholds {marker}: by_group needs a newer algae_markers")
            rules.default[marker], rules.by_group[marker] = _parse_set(tax, d, f"{marker} in {p}")
        if not any(m in data for m in MARKERS):
            raise ConfigError(f"novelty thresholds: {p} has none of the markers {', '.join(MARKERS)}")
        return rules

    @classmethod
    def from_refs(cls, refs: Path | str | None, tax) -> "NoveltyRules":
        """The cut-offs placement itself used: each reference set's meta.json, read the way
        algae_markers' RefSet.load reads it. A marker whose meta.json cannot be read keeps
        the calls recorded at placement time."""
        rules = cls(tax=tax, placement_time=True)
        if not refs:
            return rules
        newer = hasattr(tax, "thresholds_from_dict")
        for marker in MARKERS:
            mp = Path(refs) / marker / "meta.json"
            try:
                meta = json.loads(mp.read_text(encoding="utf-8-sig"))
            except (OSError, ValueError):
                continue
            if not isinstance(meta, dict):
                log.warning("report: %s is not a JSON object; keeping the recorded %s calls", mp, marker)
                continue
            if newer and _follows_defaults(tax, meta):
                rules.default[marker] = tax.DEFAULT_THRESHOLDS[marker]
                rules.by_group[marker] = dict(getattr(tax, "DEFAULT_GROUP_THRESHOLDS", {}).get(marker, {}))
                continue
            try:
                rules.default[marker], rules.by_group[marker] = _parse_set(tax, meta.get("thresholds"), str(mp))
            except ConfigError as exc:
                log.warning("report: %s; keeping the recorded %s calls", exc, marker)
        if rules.default:
            rules.source = f"the reference sets in {refs} (as used at placement)"
        return rules

    @property
    def active(self) -> bool:
        return bool(self.default)

    def cutoffs(self, marker: str, lineage: str):
        """(Thresholds, which set) for a marker and the best reference's lineage."""
        if marker not in self.default:
            return None, ""
        groups = self.by_group.get(marker) or {}
        if groups and hasattr(self.tax, "algal_group"):
            g = self.tax.algal_group([x for x in (lineage or "").split(";") if x])
            if g in groups:
                return groups[g], g
        return self.default[marker], "default"

    def call(self, marker: str, identity: float | None, lineage: str, recorded: str) -> tuple[str, str]:
        """(novelty call, where it came from)."""
        if identity is None:
            return recorded or "no_reference_hit", "recorded"
        th, which = self.cutoffs(marker, lineage)
        if th is None:
            return recorded, "recorded"
        # placements.tsv rounds identity to 2 decimals; placement called on the exact value.
        # With the same cut-offs, a value within rounding of a cut-off keeps the recorded call.
        if self.placement_time and recorded in NOVELTY_ORDER and any(
                abs(identity - c) <= 0.005 for c in th.as_dict().values()):
            return recorded, which
        return th.novelty(identity), which

    def table(self) -> list[dict]:
        rows = []
        for m in MARKERS:
            if m not in self.default:
                rows.append({"marker": m, "set": "as recorded at placement (provisional defaults shown)",
                             **PROVISIONAL[m]})
                continue
            if m in self.default:
                rows.append({"marker": m, "set": "default", **self.default[m].as_dict()})
            for g, th in sorted((self.by_group.get(m) or {}).items()):
                rows.append({"marker": m, "set": g, **th.as_dict()})
        return rows


def _parse_set(tax, d, where: str):
    if not isinstance(d, dict):
        raise ConfigError(f"novelty thresholds {where}: expected an object of rank cut-offs")
    try:
        if hasattr(tax, "thresholds_from_dict"):
            return tax.thresholds_from_dict(d)
        return tax.Thresholds.from_dict(d), {}
    except (KeyError, TypeError, ValueError, AttributeError) as exc:
        raise ConfigError(f"novelty thresholds {where}: missing or bad value ({exc})") from None


def novelty_rank(call: str) -> int | None:
    return NOVELTY_ORDER.index(call) if call in NOVELTY_ORDER else None


# --------------------------------------------------------------------------- reading


def read_tsv(path: Path) -> list[dict]:
    try:
        with open(path, newline="", encoding="utf-8-sig") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    except FileNotFoundError:
        return []
    except (OSError, UnicodeDecodeError, csv.Error) as exc:
        log.warning("report: cannot read %s (%s)", path, exc)
        return []


def _f(v) -> float | None:
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else x


def _i(v) -> int:
    x = _f(v)
    return int(x) if x is not None else 0


def _flags(text: str, sep: str) -> list[str]:
    return [x.strip() for x in (text or "").split(sep) if x.strip()]


def _short(lineage: str) -> str:
    """'class / genus' from a 9-rank lineage, leaving out PR2 '_X' placeholders."""
    parts = [x for x in (lineage or "").split(";") if x]
    if not parts:
        return ""
    cls = parts[4] if len(parts) > 4 and not parts[4].endswith("_X") else ""
    gen = parts[7] if len(parts) > 7 and not parts[7].endswith("_X") else ""
    if cls or gen:
        return " / ".join(x for x in (cls, gen) if x)
    named = [x for x in parts if not x.endswith("_X")]
    return named[-1] if named else parts[-1]


def _rank(lineage: str, i: int) -> str:
    parts = (lineage or "").split(";")
    return parts[i] if len(parts) > i and parts[i] and not parts[i].endswith("_X") else ""


@dataclass
class JobOutputs:
    source: str                       # "results", "scratch" or ""
    qc: list[dict]
    bins: list[dict]
    placements: list[dict]
    loci: list[dict]
    ani: list[dict] = field(default_factory=list)   # genome_ani's ani.tsv
    skani: list[dict] = field(default_factory=list)  # genome_ani skani-check's skani_check.tsv ([ani] skani_check)
    organelles: list[dict] = field(default_factory=list)    # qc/organelles/organelles.tsv
    paired: list[dict] = field(default_factory=list)        # qc/organelles/paired.tsv
    qc_dir: Path | None = None                               # the qc/euk_qc folder read (its <bin>.nuclear.fa)


def find_outputs(cfg: Config, job_name: str, archived: bool = True) -> JobOutputs:
    """The job's archived results; scratch first when the archive step has not finished
    since the last reset, so a job being redone does not show the previous run."""
    arch = cfg.results_dir / job_name
    work = cfg.work / job_name if cfg.work else None
    cands = [("results", arch / "qc" / "euk_qc", arch / "placement", arch / "ani")]
    if work is not None:
        scratch = ("scratch", work / "qc" / "euk_qc", work / "place" / "markers", work / "place" / "ani")
        cands = cands + [scratch] if archived else [scratch] + cands
    for src, qc_dir, pl_dir, ani_dir in cands:
        qc = read_tsv(qc_dir / "summary.tsv")
        bins = read_tsv(pl_dir / "bins.tsv")
        org = qc_dir.parent / "organelles"
        if qc or bins or (org / "organelles.tsv").is_file():
            return JobOutputs(src, qc, bins, read_tsv(pl_dir / "placements.tsv"), read_tsv(pl_dir / "loci.tsv"),
                              read_tsv(ani_dir / "ani.tsv"), read_tsv(ani_dir / "skani_check.tsv"),
                              read_tsv(org / "organelles.tsv"), read_tsv(org / "paired.tsv"), qc_dir)
    return JobOutputs("", [], [], [], [])


# --------------------------------------------------------------------------- one bin


def _primary(placements: list[dict], marker_set, identity: float | None) -> dict | None:
    """The placement the pipeline used for a bin's nuclear or plastid call: the one with the
    identity bins.tsv reports (rbcL before plastid 16S), else the best identity."""
    for marker in marker_set:
        cand = [p for p in placements if p.get("marker") == marker]
        if not cand:
            continue
        if identity is not None:
            for p in cand:
                if _f(p.get("best_identity")) is not None and abs(_f(p["best_identity"]) - identity) < 1e-6:
                    return p
        return max(cand, key=lambda p: (_f(p.get("best_identity")) is not None, _f(p.get("best_identity")) or 0))
    return None


LINKED_18S_SUFFIX = "__linked_18S"     # algae_markers name of a bin's 18S found outside it
REVIEW_FLAGS = ("nuclear_plastid_disagree", "multiple_18S_lineages", "marker_novelty_disagree",
                "tree_disagrees_with_best_hit", "weak_tree_support", "best_hit_unnamed", "partial_query",
                "may_hold_two_eukaryotes", "chimera warning", "dominated by", "marker_set_mismatch")
HOST_FLAGS = ("host_animal", "host_land_plant", "host_fungus")
# The names algae_markers' host veto matches (its taxonomy.HOST_TAXA), used when it cannot be imported
HOST_TAXA = {"Metazoa": "animal", "Embryophyceae": "land_plant", "Fungi": "fungus"}
HOST_18S_OVERRULED = "host_18S_overruled_by_genome"
HOST_18S_UNCONFIRMED = "host_18S_but_genome_algal"
ALGAL_CALLS = ("alga", "algal_lineage_no_plastid", "plastid_bearing_unplaced")   # euk_qc alga_call
ORGANELLE_TYPES = ("plastid", "mitochondrion", "organelle_untyped")                # euk_qc organelles
ORGANELLE_KINDS = ("organelle_circle", "organelle_fragment")


# Organelle protein check. euk_qc's DIAMOND run (qc/diamond.tsv: blastx of every binned
# contig, --range-culling --top 10, so up to the hits within 10% of each region's best score)
# also covers organelle contigs, and organelle genes are compact and well represented in
# RefSeq organelle genomes and EukProt. Most protein loci almost identical to one taxon mean
# the organelle belongs to a sequenced species, whatever a single rRNA or rbcL match says.
ORG_PROT_CLOSE = 95.0      # % amino-acid identity to a taxon for a locus to count for it
ORG_PROT_MIN_LOCI = 5      # loci near-identical to one taxon needed to call the organelle known ...
ORG_PROT_MIN_FRACTION = 0.5    # ... and the share of all protein loci they must make up
ORG_PROT_MIN_LEN = 60      # aligned residues for a hit to count
ORG_PROT_OVERLAP = 0.5     # reciprocal overlap: share of the longer hit two hits must overlap to be one locus


def read_organelle_hits(path: Path | None, bins) -> dict[str, list[tuple]] | None:
    """DIAMOND hits on the contigs of the given organelle bins, keyed by bin, as
    (contig, start, end, strand, pident, bitscore, taxids, sseqid). Contigs are named
    <bin>_c<n>...; the longest matching bin name wins. None when the file is missing."""
    if path is None or not path.is_file():
        return None
    out: dict[str, list[tuple]] = {}
    names = sorted(bins, key=len, reverse=True)
    if not names:
        return out
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            q = f[0]
            b = next((n for n in names if q.startswith(n + "_c")), None)
            if b is None:
                continue
            try:
                q0, q1, aln = int(f[4]), int(f[5]), int(f[3])
                hit = (q, min(q0, q1), max(q0, q1), "+" if q1 >= q0 else "-", float(f[2]), float(f[7]),
                       tuple(t for t in f[8].split(";") if t.strip()), f[1])
            except ValueError:
                continue
            if aln >= ORG_PROT_MIN_LEN:
                out.setdefault(b, []).append(hit)
    return out


def _same_locus(a: tuple, b: tuple) -> bool:
    if a[0] != b[0] or a[3] != b[3]:
        return False
    ov = min(a[2], b[2]) - max(a[1], b[1])
    return ov > 0 and ov >= ORG_PROT_OVERLAP * max(a[2] - a[1], b[2] - b[1])


def organelle_protein_evidence(hits: list[tuple]) -> dict:
    """Group hits into protein loci (same contig and strand, reciprocal overlap), then count
    for each taxon the loci where any of its hits reaches ORG_PROT_CLOSE, so a closer hit to
    the true species is not lost behind a longer one with a higher bit score."""
    loci: list[list[tuple]] = []
    for h in sorted(hits, key=lambda h: -h[5]):
        for lc in loci:
            if _same_locus(lc[0], h):
                lc.append(h)
                break
        else:
            loci.append([h])
    if not loci:
        return {}
    per_tax: dict[str, int] = {}
    close = 0
    for lc in loci:
        taxa = {t for h in lc if h[4] >= ORG_PROT_CLOSE for t in h[6]}
        close += bool(taxa) or any(h[4] >= ORG_PROT_CLOSE for h in lc)
        for t in taxa:
            per_tax[t] = per_tax.get(t, 0) + 1
    best_tax, best_n = max(per_tax.items(), key=lambda kv: (kv[1], kv[0])) if per_tax else ("", 0)
    example = max((h for lc in loci for h in lc if best_tax in h[6] and h[4] >= ORG_PROT_CLOSE),
                  key=lambda h: h[5], default=None)
    best = sorted(max(h[4] for h in lc) for lc in loci)
    return {"loci": len(loci), "close": close, "taxid": best_tax, "taxid_loci": best_n,
            "example": example[7] if example else "", "median": best[len(best) // 2]}


def organelle_known(prot: dict) -> bool:
    n, total = prot.get("taxid_loci", 0), prot.get("loci", 0)
    return n >= ORG_PROT_MIN_LOCI and total > 0 and n / total >= ORG_PROT_MIN_FRACTION


def _kb(v) -> str:
    x = _f(v)
    return f"{x / 1e3:.1f}" if x else ""


# euk_qc's only reason for MQ when a bin meets the HQ marker targets but lacks nuclear rRNA.
# Under its default hq_rrna_rule "any" (an 18S or 28S) the reason starts with NO_RRNA_REASON,
# followed by " in the bin" and " or linked to it" in newer versions. Under "all" (the GSC MIMAG
# checklist's eukaryote rule: 18S, 28S and 5.8S, held for Dan's decision) it is NO_RRNA_PREFIX
# followed by the missing types, comma-separated.
NO_RRNA_REASON = "HQ markers, but no nuclear 18S/28S found"
NO_RRNA_PREFIX = "HQ markers, but nuclear rRNA missing: "
RRNA_AT_PLACEMENT = "HQ: nuclear 18S found at placement"



def _fasta_ids(path: Path) -> set[str]:
    """The contig names (first word of each header) of a FASTA file."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        return {line[1:].split(maxsplit=1)[0] for line in fh if line.startswith(">") and line[1:].strip()}


def nuclear_18s_loci(qc_dir: Path | None, bin_name: str, loci: list[dict]) -> int | None:
    """The 18S loci placement found on the contigs euk_qc kept as nuclear (its <bin>.nuclear.fa),
    or None when that file or loci.tsv is missing. Partial loci count, as euk_qc counts a
    partial barrnap hit. Loci on contigs euk_qc removed (prokaryote, host, foreign eukaryote,
    short) or typed as organelle do not count."""
    nuc = qc_dir / f"{bin_name}.nuclear.fa" if qc_dir is not None else None
    if nuc is None or not loci or not nuc.is_file():
        return None
    try:
        ids = _fasta_ids(nuc)
    except OSError:
        return None
    return sum(1 for r in loci if r.get("bin") == bin_name and r.get("marker") == "18S"
               and (r.get("contig") or "").split(maxsplit=1)[0] in ids)


def missing_rrna(qc: dict | None) -> list[str] | None:
    """The rRNA types that alone kept the bin from HQ (euk_qc graded it MQ with that one reason),
    or None when the bin was graded MQ (or anything else) for any other reason."""
    if not qc or qc.get("tier") != "MQ":
        return None
    reasons = _flags(qc.get("reasons", ""), "|")
    if len(reasons) != 1:
        return None
    if reasons[0].startswith(NO_RRNA_REASON):
        return ["18S", "28S"]
    if reasons[0].startswith(NO_RRNA_PREFIX):
        return [x.strip() for x in reasons[0][len(NO_RRNA_PREFIX):].split(",") if x.strip()]
    return None


def held_back_only_by_rrna(qc: dict | None) -> bool:
    """euk_qc graded the bin MQ only for want of nuclear rRNA, and an 18S would complete its rule:
    under "any" (the default, and every table from before the rule was configurable) an 18S is
    enough; under "all" only when the 18S is the one type missing."""
    missing = missing_rrna(qc)
    if not missing or "18S" not in missing:
        return False
    rule = (qc.get("hq_rrna_rule") or "any").strip()
    return rule == "any" or missing == ["18S"]


# A bin's linked 18S (link-rrna tied an rDNA component outside the bin to it through the graph)
# must name the same organism as the bin. Ace Lake SRR7528442 ns1bin0000: a 754 bp partial 18S
# of Mantoniella antarctica (component depth 119, bin 11.9) was linked to a Micromonas genome
# (99.3% ANI, 1,505 of 1,537 contigs' proteins), and it alone made the bin HQ. Depth is no test:
# rDNA is high-copy (C. reinhardtii's linked components read 33 to 69 copies). The lineage is.
LINKED_18S_OTHER = "linked_18S_other_organism"
LINKED_18S_NOT_HQ = "HQ only with a linked 18S of another organism"
PR2_GENUS_RANK = 7          # PR2 lineages: domain;supergroup;division;subdivision;class;order;family;genus;species
RRNA_TYPES_ALL = ("18S", "28S", "5.8S")


def _pr2_names(lineage: str) -> list[str]:
    """PR2 ranks, with placeholders ("Chlorophyta_X", "Dinophyceae_XXX", "Novel-clade-2") as ""."""
    out = []
    for x in (lineage or "").split(";"):
        x = x.strip()
        out.append("" if (not x or "_X" in x or x.startswith(("Novel-clade", "Clade_"))) else x)
    return out


_NO_GENUS_WORDS = {"uncultured", "unclassified", "unidentified", "environmental"}
_HIGHER_TAXON = re.compile(r"(phyta|phytina|phyceae|phycidae|ales|aceae)$")


def ncbi_genus(organism: str) -> str:
    """The genus in an NCBI name, or "" when it gives none: "uncultured Micromonas" -> Micromonas,
    "[Myrmecia] bisecta" -> Myrmecia, "Trebouxiophyceae sp. KSI-1" -> ""."""
    w = [x for x in (organism or "").replace("[", "").replace("]", "").split() if x.lower() not in _NO_GENUS_WORDS]
    return w[0] if w and w[0][:1].isupper() and not _HIGHER_TAXON.search(w[0]) else ""


def linked_18s_conflict(linked_lineage: str, own_18s_lineage: str, bin_genus: str) -> str:
    """Why a linked 18S names another organism than the bin, or "".

    - The bin's own 18S (placed in the bin) and the linked one name different taxa at a rank
      where both have a real name (placeholders skipped).
    - The linked 18S names a genus, and it is not the bin's genus (genome ANI's known species,
      or a g__ in euk_qc's protein lineage), synonyms allowed."""
    ln = _pr2_names(linked_lineage)
    if not any(ln):
        return ""
    own = _pr2_names(own_18s_lineage)
    for rank, (a, b) in enumerate(zip(own, ln)):
        if a and b and a != b:
            return f"the bin's own 18S says {a}, the linked one {b}"
    genus = ln[PR2_GENUS_RANK] if len(ln) > PR2_GENUS_RANK else ""
    if genus and bin_genus and genus not in genus_names(bin_genus) and bin_genus not in genus_names(genus):
        return f"the linked 18S says {genus}, the bin's genome {bin_genus}"
    return ""


def hq_without_linked_rrna(qc: dict) -> bool:
    """Whether euk_qc's rRNA rule for HQ holds on the rRNA found in the bin alone."""
    own = set(_flags(qc.get("nuclear_rrna", ""), ","))
    if (qc.get("hq_rrna_rule") or "any").strip() == "all":
        return all(t in own for t in RRNA_TYPES_ALL)
    return bool(own & {"18S", "28S"})


ANI_REVIEW_FLAGS = ("partial_match_at_species_level", "two_species_at_95", "ani_near_cutoff",
                    "low_assessed_fraction", "unchecked_assemblies_in_genus", "two_species_mix")
# genome_ani two_species_mix: 12% or more of the bin is closer to a second species in the catalog,
# which markers miss when the two are sisters (shared single-copy genes). Over MIMAG's 10%
# contamination for HQ, so with [report] mix_caps_hq an HQ bin with it is graded MQ.
MIX_CAPS_TIER = {"HQ": "MQ"}
# pyskani's second opinion ([ani] skani_check): review flags only, never a change of call
SKANI_REVIEW_FLAGS = ("skani_says_new", "skani_says_known", "skani_unchecked")
FIRST_GENOME_CALLS = ("new_species", "no_close_genome")
# A marker novelty claim counts only when genome_ani found no genome of the species: these calls.
# A missing ANI result, not_assessed or a near-cutoff known_species leave the claim unconfirmed.
NOVELTY_GENOME_CALLS = ("new_species", "no_close_genome")
# With a relative's genome over 25% of the bin (genome_ani new_species), the deepest headline call.
NOVELTY_CAP_WITH_RELATIVE = "new_species_candidate"


def _host_of(lineage: str, tax=None) -> str:
    """The host category (animal, land_plant, fungus) a lineage names, or ''."""
    names = tuple(x for x in (lineage or "").split(";") if x)
    fn = getattr(tax, "host_category", None) if tax is not None else None
    if fn is not None:
        return fn(names) or ""
    return next((HOST_TAXA[n] for n in names if n in HOST_TAXA), "")


def _p_lineage(p: dict) -> str:
    return p.get("blast_lineage") or p.get("tree_lineage") or ""


def host_18s_overruled(host: str, tier: str, alga: str, pls: list[dict], ani: dict, plastid_seen: bool,
                       tax=None) -> tuple[bool, list[str]]:
    """Whether algae_markers' host veto (its chosen 18S names Metazoa, Embryophyceae or Fungi)
    should stand down because the genome says alga. algae_markers picks one 18S per bin, the
    longest-scoring locus, so a single full-length fungal rDNA contig binned with an alga
    whose own 18S copies are partial or a little shorter names the whole bin (SRR12886061
    and SRR29605939, 2026-12-17). The veto stands down only when euk_qc's genome-wide vote
    calls the bin algal and something independent agrees: a genome ANI match to a catalog
    alga, an 18S on another contig of the bin outside the host clades, or a plastid marker.
    Returns (overruled, the evidence used)."""
    if not host or tier == "rejected" or alga not in ALGAL_CALLS:
        return False, []
    why = []
    if ani.get("call") == "known_species" and ani.get("best_group"):
        why.append(f"genome ANI {ani.get('ani', '')}% to {ani.get('best_organism') or ani.get('best_ref', '')}")
    algal_18s = [p for p in pls if p.get("marker") == "18S" and _p_lineage(p) and not _host_of(_p_lineage(p), tax)]
    if algal_18s:
        n18 = sum(1 for p in pls if p.get("marker") == "18S")
        why.append(f"{len(algal_18s)} of {n18} 18S loci outside the host clades")
    if plastid_seen:
        why.append("plastid marker found")
    return bool(why), why


def bin_row(job, bin_name: str, qc: dict | None, summ: dict | None, pls: list[dict],
            rules: NoveltyRules, circular: bool, count_tiers, org: dict | None = None,
            paired: dict | None = None, ani: dict | None = None, nuclear_18s: int | None = None,
            linked: dict | None = None, prot: dict | None = None) -> dict:
    qc = qc or {}
    prot = prot or {}
    summ = summ or {}
    org = org or {}
    paired = paired or {}
    ani = ani or {}
    linked = linked or {}
    tier = qc.get("tier", "")
    qc_reasons = qc.get("reasons", "")
    if held_back_only_by_rrna(qc) and (nuclear_18s or 0) >= 1:
        # euk_qc held the bin at MQ for want of nuclear rRNA and an 18S completes its rule;
        # placement found one on a contig euk_qc kept as nuclear, so the bin is HQ
        tier = "HQ"
        qc_reasons = qc_reasons + " | " + RRNA_AT_PLACEMENT
    org_type = org.get("category", "") if org.get("category") in ORGANELLE_TYPES else ""
    if qc:
        kind = "nuclear_bin"
    elif circular or org.get("kind") == "circle":
        kind = "organelle_circle"
    elif org_type:
        kind = "organelle_fragment"
    else:
        kind = "not_checked"
    if kind in ORGANELLE_KINDS and org_type in ("", "organelle_untyped") \
            and _i(summ.get("n_rbcL")) + _i(summ.get("n_16S_plastid")) > 0:
        org_type = "plastid (by marker)"     # rbcL or plastid 16S found on it at placement
    nuc_id = _f(summ.get("nuclear_best_identity"))
    pla_id = _f(summ.get("plastid_best_identity"))
    pn = _primary(pls, ("18S",), nuc_id)
    pp = _primary(pls, PLASTID_MARKERS, pla_id)
    nuc_lin = summ.get("nuclear_lineage", "")
    nuc_recorded = summ.get("nuclear_novelty", "")
    p_flags = _flags(summ.get("flags", ""), ",")
    host = next((f for f in p_flags if f in HOST_FLAGS), "")
    alga = qc.get("alga_call", "")
    plastid_seen = _i(summ.get("n_rbcL")) + _i(summ.get("n_16S_plastid")) > 0
    host_overruled, host_why = host_18s_overruled(host, tier, alga, pls, ani, plastid_seen, rules.tax)
    if host_overruled:
        # The host 18S is a contaminant contig in an algal bin: name the bin from its own 18S
        # copies (the best of those outside the host clades), or from no 18S if it has none.
        own = [p for p in pls if p.get("marker") == "18S" and _p_lineage(p) and not _host_of(_p_lineage(p), rules.tax)]
        pn = max(own, key=lambda p: (_f(p.get("best_identity")) or 0, _f(p.get("query_length")) or 0)) if own else None
        nuc_lin = _p_lineage(pn) if pn else ""
        nuc_id = _f(pn.get("best_identity")) if pn else None
        nuc_recorded = pn.get("novelty", "") if pn else ""

    def call_for(p, recorded):
        if p is None:
            return recorded or "", ""
        return rules.call(p["marker"], _f(p.get("best_identity")),
                          p.get("best_ref_lineage") or p.get("blast_lineage", ""),
                          recorded or p.get("novelty", ""))
    nuc_call, nuc_src = call_for(pn, nuc_recorded)
    pla_call, pla_src = call_for(pp, summ.get("plastid_novelty", ""))
    org_review = []
    if kind in ORGANELLE_KINDS and org_type == "mitochondrion" and pp and pp.get("marker") == "16S_plastid" \
            and not _i(summ.get("n_rbcL")):
        # a "plastid 16S" on a contig whose proteins are mitochondrial is the mitochondrial
        # rRNA matched against plastid references: no plastid novelty can rest on it
        pla_call, pla_src = "", ""
        org_review.append("plastid_16S_on_mitochondrion")

    # The headline novelty is the more conservative of the two markers: a plastid-only
    # gap is often a reference gap (marker_placement README), so a claim needs both.
    ranked = [(novelty_rank(c), c, m) for c, m in ((nuc_call, "18S"), (pla_call, pp["marker"] if pp else ""))
              if novelty_rank(c) is not None]
    has_18s = novelty_rank(nuc_call) is not None
    if ranked:
        r, novelty, basis = min(ranked)
        if not has_18s:
            basis += " only"
        if len(ranked) == 2:
            basis = "18S+" + ranked[1][2] if ranked[0][2] == "18S" else ranked[0][2] + "+18S"
            basis += " (conservative)" if ranked[0][0] != ranked[1][0] else ""
    else:
        novelty, basis = "", ""

    q_flags = _flags(qc.get("flags", ""), "|")
    if tier == "rejected":
        call = "rejected"
    elif host and not host_overruled:
        call = "host"
    elif alga == "not_algal":
        call = "not_algal"
    elif not novelty:
        call = "unplaced"
    else:
        call = novelty
    if kind in ORGANELLE_KINDS and call not in ("host", "unplaced"):
        call = "organelle:" + call

    review = sorted({f for f in p_flags + q_flags for key in REVIEW_FLAGS if key in f})
    if host_overruled:
        review.append(HOST_18S_OVERRULED)
    elif host and alga in ALGAL_CALLS and tier != "rejected":
        review.append(HOST_18S_UNCONFIRMED)    # euk_qc says alga, nothing else to back it: kept as host
    linked_conflict = ""
    if linked.get("nuclear_lineage") and kind == "nuclear_bin":
        ani_genus = ncbi_genus(ani.get("best_organism", "")) if ani.get("call") == "known_species" else ""
        qc_genus = next((t[3:] for t in (qc.get("lineage") or "").split(";") if t.startswith("g__")), "")
        linked_conflict = linked_18s_conflict(linked["nuclear_lineage"], nuc_lin,   # not a host 18S set aside above
                                              ani_genus or qc_genus)
    if linked_conflict:
        review.append(LINKED_18S_OTHER)
        if tier == "HQ" and _flags(qc.get("nuclear_rrna_linked", ""), ",") and not hq_without_linked_rrna(qc):
            # the linked component was all that met the rRNA rule: without it the bin is MQ
            tier = "MQ"
            qc_reasons = (qc_reasons + " | " if qc_reasons else "") + f"{LINKED_18S_NOT_HQ} ({linked_conflict})"
    # Genome-level check (genome_ani): a bin at 95% ANI or more over 25% of its nuclear
    # contigs to a published genome is that species, whatever the markers say (a marker gap
    # is a gap in the marker references, which lack many sequenced species).
    ani_call = ani.get("call", "")
    a_flags = _flags(ani.get("flags", ""), ",")
    review += [f"ani_{f}" if not f.startswith("ani_") else f for f in a_flags if f in ANI_REVIEW_FLAGS]
    if ani.get("skani_flag") in SKANI_REVIEW_FLAGS:
        review.append(ani["skani_flag"])
    if rules.mix_caps_hq and "two_species_mix" in a_flags and tier in MIX_CAPS_TIER:
        tier = MIX_CAPS_TIER[tier]
        review.append("two_species_mix_caps_hq")
    ani_org = ani.get("best_organism", "")
    borderline = "ani_near_cutoff" in a_flags
    if ani_call == "known_species" and borderline and call.startswith(("new_", "organelle:new_")):
        # within the band where k-mer ANI can read high (uneven divergence): not enough to
        # overrule the markers; keep the candidate and have someone look at it
        review.append("ani_borderline_same_species")
    elif ani_call == "known_species" and call not in ("rejected", "host", "not_algal"):
        marker_call = call
        call, novelty_basis_ani = "known_species", f"genome ANI {ani.get('ani', '')}% to {ani_org or ani.get('best_ref', '')}"
        if kind == "organelle_circle":
            call = "organelle:" + call
        if marker_call.startswith("new_") or marker_call.startswith("organelle:new_"):
            review.append("ani_same_species_markers_novel")
        basis = novelty_basis_ani + (f" (markers: {marker_call})" if marker_call not in ("unplaced", "known_species") else "")
    elif ani_call == "new_species" and novelty == "known_species" and tier in count_tiers:
        # a related genome exists but below 95%: the 18S may not separate the two species
        review.append("ani_new_species_markers_known")
    elif rules.needs_genome and ani_call == "new_species" \
            and (novelty_rank(call) or 0) > novelty_rank(NOVELTY_CAP_WITH_RELATIVE):
        # A genome shares a quarter of the bin at 87% identity or more: a relative in the same
        # genus (25 of 26 such calls in the blind test with the species hidden; 1 of 122 with
        # the genus hidden, and that one was the same family). The marker call of a new genus
        # or deeper contradicts the genome, so the headline stops at a new species.
        marker_call = call
        call = NOVELTY_CAP_WITH_RELATIVE
        review.append("ani_relative_caps_marker_novelty")
        basis = (f"capped by genome ANI {ani.get('ani', '')}% over {ani.get('af_query', '')}% of the bin to "
                 f"{ani_org or ani.get('best_ref', '')} (markers: {marker_call}, {basis})")
    prot_known = (kind in ORGANELLE_KINDS and organelle_known(prot)
                  and call not in ("rejected", "host", "not_algal"))
    if prot_known:
        marker_call = call
        call = "organelle:known_species"
        basis = (f"organelle proteins: {prot['taxid_loci']} of {prot['loci']} loci >= {ORG_PROT_CLOSE:g}% aa "
                 f"to taxid {prot['taxid']} (e.g. {prot['example']})"
                 + (f" (markers: {marker_call})" if marker_call not in ("unplaced", "organelle:known_species") else ""))
        if marker_call.startswith("organelle:new_"):
            org_review.append("organelle_proteins_known_markers_novel")
    elif kind in ORGANELLE_KINDS and prot.get("close") and call.startswith("organelle:new_"):
        org_review.append("organelle_protein_close_relative")
    if kind in ORGANELLE_KINDS and prot.get("missing"):
        org_review.append("organelle_protein_check_missing")
    review = sorted(set(review + org_review))
    # A novelty claim needs a named 18S: a plastid-only call is often a reference gap.
    # It also needs the whole genome to agree: genome_ani must have looked and found no genome
    # of this species (new_species or no_close_genome). Marker novelty alone over-calls divergent
    # strains of known species (mock v2: a known Galdieria strain called a new order).
    genome_agrees = ani_call in NOVELTY_GENOME_CALLS or not rules.needs_genome
    novel = call.startswith("new_") and tier in count_tiers and has_18s and genome_agrees
    if call.startswith("new_") and not has_18s:
        review = sorted(review + ["plastid_only_novelty"])
    if call.startswith("new_") and tier in count_tiers and has_18s and not genome_agrees:
        review = sorted(set(review + ["novelty_needs_genome_check"]))
    # plastid contigs alone count only through euk_qc's own threshold (plastid_bearing_unplaced)
    group = None
    if rules.tax is not None and hasattr(rules.tax, "algal_group"):
        for lin in (nuc_lin, summ.get("plastid_lineage", "")):
            group = group or rules.tax.algal_group([x for x in (lin or "").split(";") if x])
    algal = (call not in ("host", "not_algal", "rejected")
             and (alga in ALGAL_CALLS or plastid_seen or group is not None))
    # a bin with a 95% match over part of it (a shared fragment) is not counted as a first genome
    first_genome = (algal and tier in count_tiers and kind == "nuclear_bin" and ani_call in FIRST_GENOME_CALLS
                    and "partial_match_at_species_level" not in a_flags)
    expected = (job.info.get("dominant_genus") or "").strip()
    lineages = [nuc_lin, summ.get("plastid_lineage", ""), qc.get("lineage", "")]
    if ani_call == "known_species":
        lineages.append(ani_org)        # 'Coccomyxa subellipsoidea C-169': the genome is that species
    seen = bool(expected) and any(g in (l or "").replace(";", " ").split()
                                  for g in genus_names(expected) for l in lineages)

    in_bp = _f(qc.get("input_bp"))
    removed = sum(_f(qc.get(k)) or 0 for k in ("removed_prokaryote_bp", "removed_host_bp",
                                               "removed_foreign_eukaryote_bp"))
    return {
        "job": job.name, "rank": job.rank, "slice": job.slice, "habitat": job.info.get("habitat", ""),
        "expected_genus": expected, "bin": bin_name, "kind": kind,
        "tier": tier, "qc_tier": qc.get("tier", ""), "alga_call": alga,
        "completeness": qc.get("completeness", ""),
        # the duplication the tier used (raw by default: euk_qc params.tier_duplication); older
        # summaries have no duplication_tier and graded on the effective value
        "contamination": qc.get("duplication_tier") or qc.get("duplication_effective", ""),
        "duplication_raw": qc.get("duplication", ""),
        "duplication_effective": qc.get("duplication_effective", ""),
        "nuclear_rrna": qc.get("nuclear_rrna", ""),
        "missing_rrna": qc.get("missing_rrna", ""),
        "reference_completeness": qc.get("reference_completeness", ""),
        "reference_duplication": qc.get("reference_duplication", ""),
        "eukcc_completeness": qc.get("eukcc_completeness", ""),
        "eukcc_contamination": qc.get("eukcc_contamination", ""),
        "removed_pct": f"{100 * removed / in_bp:.1f}" if in_bp else "",
        "strict_score": qc.get("strict_score", ""),
        "chimera": qc.get("chimera", ""), "host_veto": qc.get("host_veto", ""),
        "nuclear_mb": f"{_f(qc.get('nuclear_bp')) / 1e6:.2f}" if _f(qc.get("nuclear_bp")) is not None else "",
        "plastid_kb": f"{_f(qc.get('plastid_bp')) / 1e3:.1f}" if _f(qc.get("plastid_bp")) is not None else "",
        "plastid_circular": qc.get("plastid_circular", ""),
        "mito_kb": f"{_f(qc.get('mitochondrion_bp')) / 1e3:.1f}" if _f(qc.get("mitochondrion_bp")) is not None else "",
        "mito_circular": qc.get("mitochondrion_circular", ""),
        "organelle_type": org_type,
        "organelle_kb": _kb(org.get("bp")) if kind in ORGANELLE_KINDS else "",
        "paired_bin": org.get("paired_bin", ""),
        "pair_basis": org.get("pair_basis", ""),
        "paired_plastid_kb": _kb(paired.get("paired_plastid_bp")),
        "paired_mito_kb": _kb(paired.get("paired_mitochondrion_bp")),
        "paired_organelles": ",".join(x for k in ("paired_plastid_files", "paired_mitochondrion_files",
                                                  "paired_untyped_files")
                                      for x in (paired.get(k) or "").split(",") if x),
        "qc_lineage": qc.get("lineage", ""),
        "n_18S": summ.get("n_18S", ""), "n_rbcL": summ.get("n_rbcL", ""),
        "n_16S_plastid": summ.get("n_16S_plastid", ""),
        "nuclear_taxon": _short(nuc_lin),
        "nuclear_identity": (pn or {}).get("best_identity", "") if host_overruled else summ.get("nuclear_best_identity", ""),
        "nuclear_best_ref": (pn or {}).get("best_ref", ""),
        "nuclear_novelty": nuc_call, "nuclear_novelty_recorded": nuc_recorded,
        "nuclear_tree": _short((pn or {}).get("tree_lineage", "")),
        "nuclear_tree_support": (pn or {}).get("tree_support", ""),
        "linked_18S_taxon": _short(linked.get("nuclear_lineage", "")),
        "linked_18S_identity": linked.get("nuclear_best_identity", ""),
        "plastid_marker": (pp or {}).get("marker", ""),
        "plastid_taxon": _short(summ.get("plastid_lineage", "")),
        "plastid_identity": summ.get("plastid_best_identity", ""),
        "plastid_novelty": pla_call, "plastid_novelty_recorded": summ.get("plastid_novelty", ""),
        "plastid_tree": _short((pp or {}).get("tree_lineage", "")),
        "plastid_tree_support": (pp or {}).get("tree_support", ""),
        "ani_call": ani_call, "ani": ani.get("ani", ""), "ani_af": ani.get("af_query", ""),
        "ani_ref": ani.get("best_ref", ""), "ani_organism": ani_org, "ani_group": ani.get("best_group", ""),
        "ani_mix_pct": ani.get("second_closer_pct", ""), "ani_mix_with": ani.get("mix_with", ""),
        "linked_18S_conflict": linked_conflict,
        "first_genome": "yes" if first_genome else "",
        "organelle_protein_loci": prot.get("loci", ""), "organelle_protein_close": prot.get("close", ""),
        "organelle_protein_taxid": prot.get("taxid", ""), "organelle_protein_taxid_loci": prot.get("taxid_loci", ""),
        "organelle_protein_median": prot.get("median", ""),
        "novelty": novelty, "novelty_basis": basis,
        "novelty_source": ",".join(sorted({s for s in (nuc_src, pla_src) if s})),
        "call": call, "algal": "yes" if algal else "", "algal_group": group or "",
        "novel_candidate": "yes" if novel else "",
        "matches_expected_genus": ("yes" if seen else "no") if expected else "",
        "needs_review": "; ".join(review),
        "class": _rank(nuc_lin, 4) or _rank(summ.get("plastid_lineage", ""), 4),
        "flags": "; ".join(p_flags + q_flags + ([f"{HOST_18S_OVERRULED}: {host} 18S set aside, "
                                                  + ", ".join(host_why)] if host_overruled else [])),
        "reasons": qc_reasons,
        # full 9-rank lineages, for the dashboard's tree view (JSON only, not in pilot_bins.tsv)
        "lineage_18S": summ.get("nuclear_lineage", "") or "",
        "lineage_plastid": summ.get("plastid_lineage", "") or "",
        "tree_lineage_18S": (pn or {}).get("tree_lineage", "") or "",
    }


def _tier_key(r: dict):
    t = r.get("tier", "")
    return (TIER_ORDER.index(t) if t in TIER_ORDER else len(TIER_ORDER),
            -(_f(r.get("completeness")) or -1), r["bin"])


# --------------------------------------------------------------------------- one job


def job_rows(cfg: Config, job, st: dict, rules: NoveltyRules, count_tiers) -> tuple[dict, list[dict]]:
    out = find_outputs(cfg, job.name, archived=st["stages"]["archive"]["status"] == "done")
    qc_by = {r.get("bin", ""): r for r in out.qc if r.get("bin")}
    bins_by = {r.get("bin", ""): r for r in out.bins if r.get("bin")}
    # an 18S outside the bins that link-rrna tied to one: shown on that bin's row, not as a bin
    linked_by = {b[:-len(LINKED_18S_SUFFIX)]: bins_by.pop(b) for b in list(bins_by)
                 if b.endswith(LINKED_18S_SUFFIX)}
    locus_bin = {r.get("locus_id", ""): r.get("bin", "") for r in out.loci}
    pls_by: dict[str, list[dict]] = {}
    for p in out.placements:
        b = locus_bin.get(p.get("locus_id", "")) or p.get("locus_id", "").split(":", 1)[0]
        pls_by.setdefault(b, []).append(p)
    glob = cfg.raw["place"]["circular_glob"]
    ani_by = {r.get("bin", ""): r for r in out.ani if r.get("bin")}
    for r in out.skani:
        if r.get("bin") in ani_by:
            ani_by[r["bin"]] = {**ani_by[r["bin"]], "skani_flag": r.get("flag", "")}
    org_by = {r.get("file", ""): r for r in out.organelles if r.get("file")}
    paired_by = {r.get("bin", ""): r for r in out.paired if r.get("bin")}
    org_names = [n for n, r in org_by.items() if r.get("category") in ORGANELLE_TYPES]
    org_hits = read_organelle_hits(out.qc_dir.parent / "diamond.tsv" if out.qc_dir else None, org_names)
    rows = []
    for name in list(dict.fromkeys(list(qc_by) + list(bins_by) + org_names)):
        rows.append(bin_row(job, name, qc_by.get(name), bins_by.get(name), pls_by.get(name, []), rules,
                            bool(glob) and fnmatch.fnmatch(name, glob), count_tiers,
                            org_by.get(name), paired_by.get(name), ani_by.get(name),
                            nuclear_18s_loci(out.qc_dir, name, out.loci)
                            if held_back_only_by_rrna(qc_by.get(name)) else None,
                            linked=linked_by.get(name),
                            prot=(({"missing": True} if org_hits is None
                                   else organelle_protein_evidence(org_hits.get(name, [])))
                                  if name in org_names else None)))
    rows.sort(key=_tier_key)

    s = st["stages"]
    facts = {k: (s[k].get("facts") or {}) for k in STAGES}
    failed = next((k for k in STAGES if s[k]["status"] == "failed"), "")
    total = sum(s[k].get("seconds") or 0 for k in STAGES)
    tiers = {t: sum(1 for r in rows if r["tier"] == t) for t in TIER_ORDER}
    nuclear = [r for r in rows if r["kind"] == "nuclear_bin"]
    best = nuclear[0] if nuclear and nuclear[0]["tier"] not in ("rejected", "") else None
    expected = (job.info.get("dominant_genus") or "").strip()
    found = any(r["matches_expected_genus"] == "yes" and r["tier"] != "rejected" for r in rows)
    peak = [x for x in (facts["assemble"].get("peak_ram_gb"), facts["bin"].get("peak_ram_gb")) if x]
    sample = {
        "rank": job.rank, "job": job.name, "slice": job.slice, "habitat": job.info.get("habitat", ""),
        "expected_genus": expected, "status": st["status"], "failed_step": failed,
        "error": (st.get("error") or "")[:200].replace("\t", " ").replace("\n", " "),
        "bins": facts["bin"].get("bins", ""), "checked": len(nuclear),
        **tiers,
        "organelle_circles": sum(1 for r in rows if r["kind"] == "organelle_circle"),
        "organelles_paired": sum(1 for r in rows if r["kind"] in ORGANELLE_KINDS and r["paired_bin"]),
        "algal_bins": sum(1 for r in nuclear if r["alga_call"] == "alga" and r["tier"] != "rejected"),
        "algal_genomes": sum(1 for r in nuclear if r["tier"] in count_tiers and r["algal"]),
        "novel_candidates": sum(1 for r in rows if r["novel_candidate"]),
        "ani_checked": sum(1 for r in rows if r["ani_call"]) if out.ani else "",
        "ani_known_species": sum(1 for r in rows if r["ani_call"] == "known_species") if out.ani else "",
        "first_genomes": sum(1 for r in rows if r["first_genome"]) if out.ani else "",
        "best_bin": best["bin"] if best else "", "best_tier": best["tier"] if best else "",
        "best_completeness": best["completeness"] if best else "",
        "best_contamination": best["contamination"] if best else "",
        "best_taxon": (best["nuclear_taxon"] or best["plastid_taxon"] or best["qc_lineage"]) if best else "",
        "best_call": best["call"] if best else "",
        "expected_genus_found": ("yes" if found else ("no" if rows else "")) if expected else "",
        "total_h": f"{total / 3600:.2f}" if total else "",
        "peak_ram_gb": max(peak) if peak else "",
        "outputs": out.source,
    }
    return sample, rows


SAMPLE_COLUMNS = ["rank", "job", "slice", "habitat", "expected_genus", "status", "failed_step", "error",
                  "bins", "checked", "HQ", "MQ", "LQ", "unscored", "rejected", "organelle_circles",
                  "organelles_paired", "algal_bins", "algal_genomes", "novel_candidates", "ani_checked",
                  "ani_known_species", "first_genomes", "best_bin", "best_tier", "best_completeness",
                  "best_contamination", "best_taxon", "best_call", "expected_genus_found", "total_h",
                  "peak_ram_gb", "outputs"]
BIN_COLUMNS = ["job", "rank", "slice", "habitat", "expected_genus", "bin", "kind", "tier", "qc_tier", "alga_call",
               "completeness", "contamination", "duplication_raw", "duplication_effective",
               "nuclear_rrna", "missing_rrna", "reference_completeness", "reference_duplication",
               "eukcc_completeness", "eukcc_contamination",
               "removed_pct", "strict_score", "chimera", "host_veto",
               "nuclear_mb", "plastid_kb", "plastid_circular", "mito_kb", "mito_circular",
               "organelle_type", "organelle_kb", "paired_bin", "pair_basis", "paired_plastid_kb", "paired_mito_kb",
               "paired_organelles", "qc_lineage", "n_18S", "n_rbcL", "n_16S_plastid",
               "nuclear_taxon", "nuclear_identity", "nuclear_best_ref", "nuclear_novelty",
               "nuclear_novelty_recorded", "nuclear_tree", "nuclear_tree_support",
               "linked_18S_taxon", "linked_18S_identity",
               "plastid_marker", "plastid_taxon", "plastid_identity", "plastid_novelty",
               "plastid_novelty_recorded", "plastid_tree", "plastid_tree_support",
               "ani_call", "ani", "ani_af", "ani_ref", "ani_organism", "ani_group", "first_genome",
               "organelle_protein_loci", "organelle_protein_close", "organelle_protein_taxid",
               "organelle_protein_taxid_loci", "organelle_protein_median",
               "novelty", "novelty_basis", "novelty_source", "call", "algal", "algal_group", "novel_candidate",
               "matches_expected_genus", "needs_review", "class", "flags", "reasons",
               "ani_mix_pct", "ani_mix_with",   # appended: genome_ani two_species_mix
               "linked_18S_conflict"]           # appended: a linked 18S of another organism


# --------------------------------------------------------------------------- roll-up


def rollup(samples: list[dict], bins: list[dict], rules: NoveltyRules, count_tiers) -> dict:
    status: dict[str, int] = {}
    for s in samples:
        status[s["status"]] = status.get(s["status"], 0) + 1
    fail_steps: dict[str, int] = {}
    for s in samples:
        if s["status"] == "failed":
            fail_steps[s["failed_step"] or "?"] = fail_steps.get(s["failed_step"] or "?", 0) + 1
    nuclear = [b for b in bins if b["kind"] == "nuclear_bin"]
    tiers = {t: sum(1 for b in nuclear if b["tier"] == t) for t in TIER_ORDER}
    good = [b for b in nuclear if b["tier"] in count_tiers]
    by_call: dict[str, dict[str, int]] = {}
    for b in good:
        by_call.setdefault(b["call"], {t: 0 for t in count_tiers})[b["tier"]] += 1
    call_order = NOVELTY_ORDER + ["unplaced", "not_algal", "host", "rejected"]
    calls = [{"call": c, **by_call[c], "total": sum(by_call[c].values())}
             for c in sorted(by_call, key=lambda c: call_order.index(c) if c in call_order else 99)]
    classes: dict[str, int] = {}
    for b in good:
        if not b["algal"]:
            continue
        k = b["class"] or "(no marker)"
        classes[k] = classes.get(k, 0) + 1

    groups = {}
    for key in ("slice", "habitat"):
        g: dict[str, dict] = {}
        for s in samples:
            v = s[key] or "(none)"
            row = g.setdefault(v, {key: v, "jobs": 0, "done": 0, "HQ": 0, "MQ": 0, "algal genomes": 0,
                                   "novel": 0})
            row["jobs"] += 1
            row["done"] += s["status"] == "done"
            row["HQ"] += s["HQ"]
            row["MQ"] += s["MQ"]
            row["algal genomes"] += s["algal_genomes"]
            row["novel"] += s["novel_candidates"]
        for row in g.values():
            row["per done job"] = f"{row['algal genomes'] / row['done']:.2f}" if row["done"] else ""
        groups[key] = sorted(g.values(), key=lambda r: (-r["algal genomes"], r[key]))

    controls = [s for s in samples if (s["slice"] or "").startswith("E")]
    novel = sorted((b for b in bins if b["novel_candidate"]),
                   key=lambda b: (novelty_rank(b["novelty"]) is None, -(novelty_rank(b["novelty"]) or 0),
                                  _tier_key(b)))
    ani_by: dict[str, dict[str, int]] = {}
    for b in good:
        c = b["ani_call"] or "not_checked"
        ani_by.setdefault(c, {t: 0 for t in count_tiers})[b["tier"]] += 1
    ani_order = ["known_species", "new_species", "no_close_genome", "not_assessed", "not_checked"]
    ani_calls = [{"genome ANI call": c, **ani_by[c], "total": sum(ani_by[c].values())}
                 for c in sorted(ani_by, key=lambda c: ani_order.index(c) if c in ani_order else 99)]
    hours = [_f(s["total_h"]) for s in samples if _f(s["total_h"])]
    done_h = [_f(s["total_h"]) for s in samples if s["status"] == "done" and _f(s["total_h"])]
    rams = [_f(s["peak_ram_gb"]) for s in samples if _f(s["peak_ram_gb"])]
    thresholds = rules.table()
    return {
        "generated": now(), "jobs": len(samples), "status": status, "failed_steps": fail_steps,
        "bins_checked": len(nuclear), "organelle_circles": sum(1 for b in bins if b["kind"] == "organelle_circle"),
        "organelle_fragments": sum(1 for b in bins if b["kind"] == "organelle_fragment"),
        "organelles_paired": sum(1 for b in bins if b["kind"] in ORGANELLE_KINDS and b["paired_bin"]),
        "tiers": tiers, "count_tiers": list(count_tiers), "calls": calls,
        "classes": sorted(({"class": k, "bins": v} for k, v in classes.items()), key=lambda r: (-r["bins"], r["class"])),
        "by_slice": groups["slice"], "by_habitat": groups["habitat"],
        "controls": controls, "novel": novel,
        "ani_checked": sum(1 for b in good if b["ani_call"]), "ani_calls": ani_calls,
        "ani_known": [b for b in good if b["ani_call"] == "known_species"],
        "first_genomes": sorted((b for b in bins if b["first_genome"]), key=_tier_key),
        "review": [b for b in good if b["needs_review"]],
        "hours_total": round(sum(hours), 1), "hours_per_done_job": round(sum(done_h) / len(done_h), 2) if done_h else None,
        "peak_ram_gb": max(rams) if rams else None,
        "thresholds_source": rules.source or "", "thresholds": thresholds,
        "failures": [s for s in samples if s["status"] == "failed"],
    }


# --------------------------------------------------------------------------- rendering


def _sections(r: dict) -> list[tuple[str, list[str], list[str], list[dict]]]:
    """(heading, paragraphs, columns, rows) for each part of the roll-up."""
    st = r["status"]
    ct = "+".join(r["count_tiers"])
    status_line = ", ".join(f"{v} {k}" for k, v in sorted(st.items(), key=lambda kv: -kv[1])) or "none"
    t = r["tiers"]
    novel_n = len(r["novel"])
    sec = []
    sec.append(("Overview", [
        f"{r['jobs']} jobs: {status_line}.",
        f"{r['bins_checked']} bins went through the eukaryote check: {t['HQ']} HQ, {t['MQ']} MQ, "
        f"{t['LQ']} LQ, {t['unscored']} unscored, {t['rejected']} rejected. "
        f"{r['organelle_circles']} closed circle{'' if r['organelle_circles'] == 1 else 's'} "
        f"and {r.get('organelle_fragments', 0)} linear organelle bin"
        f"{'' if r.get('organelle_fragments', 0) == 1 else 's'} placed on their own; "
        f"{r.get('organelles_paired', 0)} of them paired with a nuclear bin.",
        f"{novel_n} {ct} bins are novelty candidates (new species or deeper on the 18S, and on the more "
        f"conservative of the 18S and plastid calls when both exist; plastid-only calls are listed "
        f"for review instead).",
        ("Novelty calls use the cut-offs from " + r["thresholds_source"] + " (table at the end)."
         if r["thresholds_source"] else
         "Novelty calls are as recorded at placement time (no thresholds file, and the reference "
         "sets or algae_markers could not be read)."),
        (f"Genome-level check: {r['ani_checked']} {ct} bins compared with published algal genomes "
         f"(ANI); {len(r['ani_known'])} are a species with a published genome, and "
         f"{len(r['first_genomes'])} algal bins have no genome of their species in the catalog (one species "
         f"found in several samples counts once per sample)."
         if r.get("ani_checked") else
         "Genome-level check (ANI against published genomes): not run yet ([ani] db not set, or no "
         "checked bins)." if "ani_checked" in r else ""),
        "Positive controls: " + r["control_check"]["line"] if r.get("control_check") else "",
        f"Compute: {r['hours_total']} h in total"
        + (f", {r['hours_per_done_job']} h per finished job" if r["hours_per_done_job"] else "")
        + (f", peak RAM {r['peak_ram_gb']} GB." if r["peak_ram_gb"] else "."),
    ], [], []))
    sec.append((f"{ct} bins by novelty call", [] if r["calls"] else ["No HQ or MQ bins yet."],
                ["call"] + r["count_tiers"] + ["total"], r["calls"]))
    sec.append((f"Novelty candidates ({ct})",
                (["Completeness and contamination are euk_qc's marker completeness and the "
                  "duplication its tier uses (raw by default, %) after cleaning. Identities are to the closest reference; the tree "
                  "columns give the 18S sister group and its support."] if r["novel"] else ["None yet."]),
                ["job", "bin", "tier", "completeness", "contamination", "nuclear_taxon", "nuclear_identity",
                 "plastid_taxon", "plastid_identity", "novelty", "novelty_basis", "nuclear_tree",
                 "nuclear_tree_support", "ani_call", "ani", "ani_af", "ani_organism", "needs_review"], r["novel"]))
    if r.get("ani_checked"):
        sec.append((f"Genome-level check: {ct} bins against published genomes (ANI)", [
            "Each bin's nuclear contigs (after euk_qc's cleaning) are compared with a catalog of published "
            "algal genomes (genome_ani: windowed k-mer ANI, one genome per species from NCBI plus any added "
            "by hand). Xu's rule: the same species when ANI is 95% or more over at least 25% of the bin "
            "(ani_af, the share of the assessed part of the bin). not_assessed: under half of the bin is in "
            "contigs long enough to assess (mostly short contigs), so there is no call; these bins are "
            "flagged ani_low_assessed_fraction for review, and the best hit is still listed. known_species overrides a marker novelty call, because the marker references lack "
            "many sequenced species. new_species: the closest genome is related but below 95%. "
            "no_close_genome: no genome in the catalog shares a quarter of the bin, which for algae usually "
            "means the species has no published genome yet, not that it is new to science. The k-mer ANI "
            "reads up to about 1 point above skani near 95% (most where divergence is uneven along the "
            "genome), so calls from 94 to 96.5% are flagged ani_near_cutoff, and such a call does not "
            "overrule a marker novelty call (flag ani_borderline_same_species instead)."], ["genome ANI call"] + r["count_tiers"] + ["total"], r["ani_calls"]))
        sec.append((f"Algal bins with no genome of their species in the catalog ({ct})",
                    [] if r["first_genomes"] else ["None yet."],
                    ["job", "bin", "tier", "completeness", "contamination", "nuclear_taxon", "novelty",
                     "ani_call", "ani", "ani_af", "ani_organism", "needs_review"], r["first_genomes"]))
        sec.append((f"{ct} bins of a species with a published genome",
                    [] if r["ani_known"] else ["None."],
                    ["job", "bin", "tier", "completeness", "ani", "ani_af", "ani_ref", "ani_organism",
                     "nuclear_taxon", "novelty", "needs_review"], r["ani_known"]))
    cc = r.get("control_check") or {"line": "", "controls": [], "checks": []}
    sec.append(("Positive controls (slice E): pass or fail",
                [cc["line"] or "No slice E jobs in this selection.",
                 "Each control is a culture of a known alga with a reference genome. The checks and their "
                 "tolerances are in pilot_runner/CONTROLS.md; every check is in controls_check.tsv."]
                if r["controls"] else ["No slice E jobs in this selection."],
                ["job", "organism", "verdict", "fails", "warnings", "bin", "tier", "completeness",
                 "contamination", "nuclear_mb", "nuclear_taxon", "nuclear_novelty", "plastid_taxon",
                 "first_problem"], cc["controls"]))
    if cc["checks"]:
        sec.append(("Positive controls: every check", [], CHECK_COLUMNS, cc["checks"]))
    sec.append((f"Algal genomes ({ct}) by class", [] if r["classes"] else ["None yet."], ["class", "bins"],
                r["classes"]))
    yield_note = [f"HQ and MQ count bins by QC tier. Algal genomes are the {ct} bins with evidence of being "
                  "an alga (euk_qc's algal call, a plastid marker or plastid contigs, or an algal 18S "
                  "lineage) and not called host or non-algal."]
    sec.append(("Yield by slice", yield_note, ["slice", "jobs", "done", "HQ", "MQ", "algal genomes", "per done job", "novel"],
                r["by_slice"]))
    sec.append(("Yield by habitat", [], ["habitat", "jobs", "done", "HQ", "MQ", "algal genomes", "per done job", "novel"],
                r["by_habitat"]))
    sec.append((f"{ct} bins that need a human look", [] if r["review"] else ["None."],
                ["job", "bin", "tier", "call", "needs_review"], r["review"]))
    fs = ", ".join(f"{v} at {k}" for k, v in sorted(r["failed_steps"].items(), key=lambda kv: -kv[1]))
    sec.append(("Failed jobs", [f"By step: {fs}."] if fs else ["None."],
                ["job", "failed_step", "error"], r["failures"]))
    sec.append(("Novelty cut-offs used (percent identity to the closest reference)", [],
                ["marker", "set"] + list(SCORED_RANKS), r["thresholds"]))
    return sec


def _cell(v) -> str:
    return "" if v is None else str(v)


def render_md(r: dict) -> str:
    out = [f"# Algae pilot results\n\nGenerated {r['generated']}. One row per bin is in `pilot_bins.tsv`, "
           "one row per sample in `pilot_samples.tsv`.\n"]
    for head, paras, cols, rows in _sections(r):
        out.append(f"## {head}\n")
        for p in paras:
            if p:
                out.append(p + "\n")
        if cols and rows:
            out.append("| " + " | ".join(cols) + " |")
            out.append("|" + "---|" * len(cols))
            for row in rows:
                out.append("| " + " | ".join(_cell(row.get(c)).replace("|", "\\|") for c in cols) + " |")
            out.append("")
    return "\n".join(out) + "\n"


def render_html(r: dict) -> str:
    e = html.escape
    out = ["<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>Algae pilot results</title>",
           "<style>body{font-family:system-ui,Segoe UI,sans-serif;margin:2rem;max-width:1400px;color:#222}"
           "table{border-collapse:collapse;margin:.5rem 0 1.5rem;font-size:.85rem}"
           "th,td{border:1px solid #ccc;padding:.25rem .5rem;text-align:left;vertical-align:top}"
           "th{background:#f2f4f3}tr:nth-child(even) td{background:#fafafa}h2{margin-top:2rem}</style>",
           "</head><body><h1>Algae pilot results</h1>",
           f"<p>Generated {e(r['generated'])}. One row per bin is in <code>pilot_bins.tsv</code>, one row per "
           "sample in <code>pilot_samples.tsv</code> (both open in Excel).</p>"]
    for head, paras, cols, rows in _sections(r):
        out.append(f"<h2>{e(head)}</h2>")
        out.extend(f"<p>{e(p)}</p>" for p in paras if p)
        if cols and rows:
            out.append("<table><tr>" + "".join(f"<th>{e(c)}</th>" for c in cols) + "</tr>")
            for row in rows:
                out.append("<tr>" + "".join(f"<td>{e(_cell(row.get(c)))}</td>" for c in cols) + "</tr>")
            out.append("</table>")
    out.append("</body></html>")
    return "\n".join(out) + "\n"


def _tsv(columns: list[str], rows: list[dict]) -> str:
    buf = io.StringIO()
    buf.write("\ufeff")   # so Excel on Windows reads the file as UTF-8
    w = csv.DictWriter(buf, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    for row in rows:
        w.writerow({k: _cell(row.get(k)).replace("\t", " ").replace("\n", " ") for k in columns})
    return buf.getvalue()


# --------------------------------------------------------------------------- entry points


def report_settings(cfg: Config, thresholds: str | Path | None = None, out: str | Path | None = None):
    rep = cfg.raw["report"]
    def expand(v):
        return Path(os.path.expandvars(os.path.expanduser(str(v)))) if v else None
    th = thresholds if thresholds is not None else rep["novelty_thresholds"]
    rules = NoveltyRules.load(expand(th), _markers_taxonomy(cfg), expand(cfg.raw["place"]["refs"]))
    out_dir = expand(out) or expand(rep["out"]) or cfg.data / "report"
    rules.needs_genome = bool(rep.get("novelty_needs_genome", True))
    rules.mix_caps_hq = bool(rep.get("mix_caps_hq", False))
    tiers = [str(t) for t in rep["count_tiers"]]
    bad = [t for t in tiers if t not in TIER_ORDER]
    if bad or not tiers:
        raise ConfigError(f"[report] count_tiers: use some of {', '.join(TIER_ORDER)} (got {tiers})")
    return rules, out_dir, tiers


def build_report(cfg: Config, jobs, store: StateStore, rules: NoveltyRules, count_tiers) -> dict:
    samples, bins = [], []
    for job in jobs:
        s, b = job_rows(cfg, job, store.load(job.name), rules, count_tiers)
        samples.append(s)
        bins.extend(b)
    controls = load_controls(cfg.raw["report"].get("controls_file"))
    try:
        max_ram = float(cfg.raw["run"]["max_ram_gb"])
    except (KeyError, TypeError, ValueError):
        max_ram = None
    cc = check_controls(samples, bins, controls, max_ram)
    roll = rollup(samples, bins, rules, count_tiers)
    roll["control_check"] = {k: cc[k] for k in ("verdict", "line", "controls", "checks")}
    return {"samples": samples, "bins": bins, "controls_check": cc["checks"], "rollup": roll}


def write_report(cfg: Config, jobs, store: StateStore, *, thresholds=None, out=None, result=None) -> Path:
    """Write the report files to the output folder. With result (a dict), the built report is
    also put there, for callers that print parts of it."""
    rules, out_dir, tiers = report_settings(cfg, thresholds, out)
    rep = build_report(cfg, jobs, store, rules, tiers)
    if result is not None:
        result.update(rep)
    files = {
        "pilot_bins.tsv": _tsv(BIN_COLUMNS, rep["bins"]),
        "pilot_samples.tsv": _tsv(SAMPLE_COLUMNS, rep["samples"]),
        "controls_check.tsv": _tsv(CHECK_COLUMNS, rep["controls_check"]),
        "pilot_report.md": render_md(rep["rollup"]),
        "pilot_report.html": render_html(rep["rollup"]),
        "pilot_report.json": json.dumps(rep, indent=1, default=str),
    }
    try:
        files["pilot_dashboard.html"] = render_dashboard(rep)
    except Exception as exc:  # the charts must never cost the report or the controls verdict
        log.warning("report: could not build pilot_dashboard.html (%s); the other report files are written", exc)
    sightings_all(cfg.results_dir, jobs, out_dir)
    locked = []
    for name, text in files.items():
        try:
            atomic_write_text(out_dir / name, text)
        except OSError as exc:  # open in Excel: Windows locks it
            locked.append(f"{name} ({exc})")
    if locked:
        log.warning("report: could not update %s; close them and run the report again", ", ".join(locked))
    return out_dir
