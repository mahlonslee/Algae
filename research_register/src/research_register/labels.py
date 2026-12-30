"""Catalogue labels (adopted 2026-12-18 from review round 4).

Three separate fields per bin plus an evidence grade, derived from the register:
- taxonomic_placement: where the bin belongs (text from the best placement evidence)
- reference_observation_status: PREVIOUSLY_OBSERVED_NAMED | PREVIOUSLY_OBSERVED_UNNAMED | NOT_OBSERVED | UNKNOWN
- species_assignment_status: PROBABLE_NAMED_SPECIES | SPECIES_UNRESOLVED | REFERENCE_INSUFFICIENT (public "species candidate" retired 2026-12-18;
  one unresolved spelling only, SPECIES_UNRESOLVED), or "-" for QC rows
- evidence_grade: E0 UNRESOLVED, E1 TAXONOMIC_PLACEMENT, E2 REFERENCE_MATCH (closest named reference reported, no species assigned), E3 PROBABLE_NAMED_SPECIES,
  E4 KNOWN_SPECIES_SUPPORTED (never assigned yet: no validated procedure). Grades are evidence levels, not probabilities.
- material_status: ORGANISM | ARTEFACT | HOST | NOT_ALGAL (QC outcomes carry no grade).

Rules: a marker-only best named match is at most E2. Genome ANI to a named genome is also held at E2 until the E3 gates
(completeness, reference AF, competing species, held-out validation) are checked; E3 is in evaluation mode. The verdict column in verdicts.tsv is kept as history.
"""
from __future__ import annotations

import csv
import os
import re

LABEL_FIELDS = ["job", "bin", "verdict", "material_status", "evidence_grade", "taxonomic_placement",
                "reference_observation_status", "species_assignment_status", "basis",
                # added 2026-12-18 (review round 6): reference match kept apart from species assignment
                "display_name", "substatus", "assigned_species", "closest_named_reference", "reference_accession",
                "reference_evidence", "identity_pct", "aligned_nt", "reference_match_only",
                "n_named_species_tied_best", "best_named_species_set"]
# Switch for the E3 grade (review round 8): off until the E3 gates are validated. While off, no label can be E3 or E4.
E3_ENABLED = False
# Pipeline E3 gate cut-offs for genome ANI
E3_ANI_MIN = 96.0
E3_QUERY_AF_MIN = 80.0
SPECIES_STATUSES = ("PROBABLE_NAMED_SPECIES", "SPECIES_UNRESOLVED", "REFERENCE_INSUFFICIENT", "-")
REFERENCE_STATUSES = ("PREVIOUSLY_OBSERVED_NAMED", "PREVIOUSLY_OBSERVED_UNNAMED", "NOT_OBSERVED", "UNKNOWN", "-")
GRADES = {"E0": "UNRESOLVED", "E1": "TAXONOMIC_PLACEMENT", "E2": "REFERENCE_MATCH",
          "E3": "PROBABLE_NAMED_SPECIES", "E4": "KNOWN_SPECIES_SUPPORTED"}
QC = {"artefact": "ARTEFACT", "contamination_or_host": "HOST", "not_algal": "NOT_ALGAL"}
# Exact needs_review tokens that mean an open species conflict. Free text is never searched for the word "conflict".
CONFLICT_TOKENS = frozenset({"ani_two_species_at_95"})


def has_conflict(reason: str) -> bool:
    """True if the reason carries a needs_review list that contains an exact conflict token."""
    m = re.search(r"needs_review:(.*)", reason or "", re.I | re.S)
    if not m:
        return False
    return any(t.strip(" .").lower() in CONFLICT_TOKENS for t in re.split(r"[;,|\s]+", m.group(1)))


def _num(v):
    """A finite float, or None for missing or garbled values."""
    try:
        x = float(str(v).strip().rstrip("%"))
    except (TypeError, ValueError):
        return None
    return x if x == x and abs(x) != float("inf") else None


def _gate(val, cutoff) -> str:
    return "not checked" if val is None else ("met" if val >= cutoff else "not met")


def _kv(text: str) -> dict:
    out = {}
    for part in (text or "").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def label_for(verdict: str, history: list[dict]) -> dict:
    pipe = next((e for e in reversed(history) if e["source"] == "pipeline"), None)     # the latest run
    kv = _kv(pipe["result"]) if pipe else {}
    placement = kv.get("nuclear_taxon") or kv.get("plastid_taxon") or kv.get("mito_taxon") or ""
    basis_txt = kv.get("novelty_basis", "")
    conflict = any(has_conflict(e.get("reason", "")) for e in history)
    ani, ani_af = _num(kv.get("ani")), _num(kv.get("ani_af"))
    genome = ani is not None and bool(kv.get("ani_organism"))  # genome evidence needs a numeric ANI and a named genome
    use_genome = False
    lab = dict(verdict=verdict, material_status="ORGANISM", taxonomic_placement=placement)
    if verdict in QC:
        lab.update(material_status=QC[verdict], evidence_grade="-", reference_observation_status="-",
                   species_assignment_status="-", basis="QC outcome, no grade")
    elif verdict == "known_species" and genome and not conflict:
        # E3 held in evaluation mode (review round 5, 2026-12-18): genome ANI alone stays E2 until gates are checked
        lab.update(evidence_grade="E2", reference_observation_status="PREVIOUSLY_OBSERVED_NAMED",
                   species_assignment_status="SPECIES_UNRESOLVED", substatus="E2_GENOME_GATES_PENDING",
                   basis=f"genome ANI to named genome ({kv.get('ani_organism')}, ANI {kv.get('ani')}, AF {kv.get('ani_af')}); "
                         f"E3 gates: ANI >= {E3_ANI_MIN:g} {_gate(ani, E3_ANI_MIN)}, query AF >= {E3_QUERY_AF_MIN:g} {_gate(ani_af, E3_QUERY_AF_MIN)}, "
                         "completeness ?, reference AF ?, competing species ?, validation no")
        use_genome = True
    elif verdict in ("known_species", "known_species_no_genome"):
        why = "two named species within ANI 95 (open conflict)" if conflict else (basis_txt or "marker match")
        lab.update(evidence_grade="E2", reference_observation_status="PREVIOUSLY_OBSERVED_NAMED",
                   species_assignment_status="SPECIES_UNRESOLVED", substatus="E2_REFERENCE_MATCH_ONLY",
                   basis=f"closest named reference only: {why}; marker-only matches are capped at E2")
    elif verdict == "previously_observed_unnamed":
        lab.update(evidence_grade="E1", reference_observation_status="PREVIOUSLY_OBSERVED_UNNAMED",
                   species_assignment_status="SPECIES_UNRESOLVED", basis="near-identical match to an unnamed reference lineage")
    else:  # unresolved, candidate_* (never asserted as novel automatically)
        g = "E1" if placement else "E0"
        lab.update(evidence_grade=g, reference_observation_status="UNKNOWN",
                   species_assignment_status="SPECIES_UNRESOLVED" if placement else "REFERENCE_INSUFFICIENT",
                   basis=f"verdict {verdict}; placement only" if placement else f"verdict {verdict}; no supported placement")
    if not E3_ENABLED and lab["evidence_grade"] in ("E3", "E4"):  # E3 and E4 stay off until validated
        lab.update(evidence_grade="E2", species_assignment_status="SPECIES_UNRESOLVED")
    lab.update(_reference_fields(kv, history, use_genome, lab, conflict))
    return lab


MARKER_SOURCES = ("plastid_marker", "18S", "organelle_ani")


def _reference_fields(kv: dict, history: list[dict], genome, lab: dict, conflict: bool = False) -> dict:
    """Closest named reference, reported as a match and never as an assigned species (no bin is E3+ yet).
    `genome` is True only when the label took the genome-ANI branch (no conflict), so genome fields never
    appear on a label graded from markers. reference_match_only is TRUE whenever a reference match is reported
    and no species is assigned; it is empty when no reference match is reported (and for QC rows)."""
    kind = kv.get("kind", "")
    what = {"nuclear_bin": "nuclear genome bin", "organelle_fragment": "organelle", "plastid": "plastid"}.get(kind, kind.replace("_", " ") or "bin")
    group = (lab.get("taxonomic_placement") or "").split("/")[0].strip()
    out = dict(assigned_species="", n_named_species_tied_best="2 or more (ANI conflict)" if conflict else "not computed", best_named_species_set="",
               closest_named_reference="", reference_accession="", reference_evidence="", identity_pct="", aligned_nt="",
               reference_match_only="")
    if lab["material_status"] != "ORGANISM":
        out["display_name"] = {"ARTEFACT": "Artefact", "HOST": "Host or contaminant DNA", "NOT_ALGAL": "Not algal"}[lab["material_status"]] + f" ({what})"
        return out
    pipe = next((e for e in reversed(history) if e["source"] == "pipeline"), {})
    marker_rows = [e for e in history if e["source"] in MARKER_SOURCES and e.get("value")]
    if genome:
        out.update(closest_named_reference=kv.get("ani_organism", ""), reference_accession=pipe.get("target", ""),
                   reference_evidence="nuclear genome ANI", identity_pct=kv.get("ani", ""))
    elif marker_rows:
        e = marker_rows[-1]
        out.update(reference_accession=e.get("target", ""), reference_evidence=f"{e['source']} ({e.get('seq_type') or 'nt'})",
                   identity_pct=e.get("value", ""), aligned_nt=e.get("aln_len", ""))
        m = re.search(r"best named (.+?) \(", e.get("result", ""))
        out["closest_named_reference"] = m.group(1) if m else ""
    elif kv.get("plastid_identity"):
        out.update(reference_accession=pipe.get("target", ""), reference_evidence="plastid marker (pipeline)",
                   identity_pct=kv.get("plastid_identity", ""))
    elif kv.get("nuclear_identity"):
        out.update(reference_accession=pipe.get("target", ""), reference_evidence="nuclear marker (pipeline)",
                   identity_pct=kv.get("nuclear_identity", ""))
    prefix = "Previously observed unnamed lineage" if lab["reference_observation_status"] == "PREVIOUSLY_OBSERVED_UNNAMED" else "Unresolved"
    ref = out.get("closest_named_reference", "")
    if genome and ref:  # genome-ANI evidence without conflict only; otherwise the taxonomic placement above
        group = ref.split()[0] + "-like"  # genus of the closest named genome, not an assignment
    out["reference_match_only"] = "TRUE" if out["reference_evidence"] and not out["assigned_species"] else ""
    out["display_name"] = f"{prefix} {group + ' ' if group else ''}{what}".strip()
    return out


def write_labels(reg) -> list[dict]:
    rows = []
    for v in reg.rebuild_verdicts():
        hist = reg.history(v["job"], v["bin"])
        rows.append(dict(job=v["job"], bin=v["bin"], **label_for(v["verdict"], hist)))
    p = os.path.join(str(reg.root), "labels.tsv")
    with open(p + ".tmp", "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, LABEL_FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    os.replace(p + ".tmp", p)
    return rows
