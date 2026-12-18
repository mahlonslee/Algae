"""Catalogue labels (adopted 2026-12-18 from review round 4).

Three separate fields per bin plus an evidence grade, derived from the register:
- taxonomic_placement: where the bin belongs (text from the best placement evidence)
- reference_observation_status: PREVIOUSLY_OBSERVED_NAMED | PREVIOUSLY_OBSERVED_UNNAMED | NOT_OBSERVED | UNKNOWN
- species_assignment_status: PROBABLE_NAMED_SPECIES | UNRESOLVED | SPECIES_UNRESOLVED | REFERENCE_INSUFFICIENT (public "species candidate" retired 2026-12-18)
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
GRADES = {"E0": "UNRESOLVED", "E1": "TAXONOMIC_PLACEMENT", "E2": "REFERENCE_MATCH",
          "E3": "PROBABLE_NAMED_SPECIES", "E4": "KNOWN_SPECIES_SUPPORTED"}
QC = {"artefact": "ARTEFACT", "contamination_or_host": "HOST", "not_algal": "NOT_ALGAL"}
CONFLICT = re.compile(r"needs_review: *ani_two_species|conflict", re.I)


def _kv(text: str) -> dict:
    out = {}
    for part in (text or "").split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def label_for(verdict: str, history: list[dict]) -> dict:
    pipe = next((e for e in history if e["source"] == "pipeline"), None)
    kv = _kv(pipe["result"]) if pipe else {}
    placement = kv.get("nuclear_taxon") or kv.get("plastid_taxon") or kv.get("mito_taxon") or ""
    basis_txt = kv.get("novelty_basis", "")
    conflict = any(CONFLICT.search(e.get("reason", "")) for e in history)
    genome = basis_txt.lower().startswith("genome ani") and kv.get("ani_organism")
    lab = dict(verdict=verdict, material_status="ORGANISM", taxonomic_placement=placement)
    if verdict in QC:
        lab.update(material_status=QC[verdict], evidence_grade="-", reference_observation_status="-",
                   species_assignment_status="-", basis="QC outcome, no grade")
    elif verdict == "known_species" and genome and not conflict:
        # E3 held in evaluation mode (review round 5, 2026-12-18): genome ANI alone stays E2 until gates are checked
        lab.update(evidence_grade="E2", reference_observation_status="PREVIOUSLY_OBSERVED_NAMED",
                   species_assignment_status="UNRESOLVED", substatus="E2_GENOME_GATES_PENDING",
                   basis=f"genome ANI to named genome ({kv.get('ani_organism')}, ANI {kv.get('ani')}, AF {kv.get('ani_af')}); "
                         "E3 gates: ANI+query AF yes, completeness ?, reference AF ?, competing species ?, validation no")
    elif verdict in ("known_species", "known_species_no_genome"):
        why = "two named species within ANI 95 (open conflict)" if conflict else (basis_txt or "marker match")
        lab.update(evidence_grade="E2", reference_observation_status="PREVIOUSLY_OBSERVED_NAMED",
                   species_assignment_status="UNRESOLVED", substatus="E2_REFERENCE_MATCH_ONLY",
                   basis=f"closest named reference only: {why}; marker-only matches are capped at E2")
    elif verdict == "previously_observed_unnamed":
        lab.update(evidence_grade="E1", reference_observation_status="PREVIOUSLY_OBSERVED_UNNAMED",
                   species_assignment_status="SPECIES_UNRESOLVED", basis="near-identical match to an unnamed reference lineage")
    else:  # unresolved, candidate_* (never asserted as novel automatically)
        g = "E1" if placement else "E0"
        lab.update(evidence_grade=g, reference_observation_status="UNKNOWN",
                   species_assignment_status="SPECIES_UNRESOLVED" if placement else "REFERENCE_INSUFFICIENT",
                   basis=f"verdict {verdict}; placement only" if placement else f"verdict {verdict}; no supported placement")
    lab.update(_reference_fields(kv, history, genome, lab))
    return lab


MARKER_SOURCES = ("plastid_marker", "18S", "organelle_ani")


def _reference_fields(kv: dict, history: list[dict], genome, lab: dict) -> dict:
    """Closest named reference, reported as a match and never as an assigned species (no bin is E3+ yet)."""
    kind = kv.get("kind", "")
    what = {"nuclear_bin": "nuclear genome bin", "organelle_fragment": "organelle", "plastid": "plastid"}.get(kind, kind.replace("_", " ") or "bin")
    group = (lab.get("taxonomic_placement") or "").split("/")[0].strip()
    out = dict(assigned_species="", n_named_species_tied_best="not computed", best_named_species_set="",
               closest_named_reference="", reference_accession="", reference_evidence="", identity_pct="", aligned_nt="",
               reference_match_only="")
    if lab["material_status"] != "ORGANISM":
        out["display_name"] = {"ARTEFACT": "Artefact", "HOST": "Host or contaminant DNA", "NOT_ALGAL": "Not algal"}[lab["material_status"]] + f" ({what})"
        return out
    pipe = next((e for e in history if e["source"] == "pipeline"), {})
    marker_rows = [e for e in history if e["source"] in MARKER_SOURCES and e.get("value")]
    if genome:
        out.update(closest_named_reference=kv.get("ani_organism", ""), reference_accession=pipe.get("target", ""),
                   reference_evidence="nuclear genome ANI", identity_pct=kv.get("ani", ""), reference_match_only="FALSE")
    elif marker_rows:
        e = marker_rows[-1]
        out.update(reference_accession=e.get("target", ""), reference_evidence=f"{e['source']} ({e.get('seq_type') or 'nt'})",
                   identity_pct=e.get("value", ""), aligned_nt=e.get("aln_len", ""), reference_match_only="TRUE")
        m = re.search(r"best named (.+?) \(", e.get("result", ""))
        out["closest_named_reference"] = m.group(1) if m else ""
    elif kv.get("plastid_identity"):
        out.update(reference_accession=pipe.get("target", ""), reference_evidence="plastid marker (pipeline)",
                   identity_pct=kv.get("plastid_identity", ""), reference_match_only="TRUE")
    elif kv.get("nuclear_identity"):
        out.update(reference_accession=pipe.get("target", ""), reference_evidence="nuclear marker (pipeline)",
                   identity_pct=kv.get("nuclear_identity", ""), reference_match_only="TRUE")
    prefix = "Previously observed unnamed lineage" if lab["reference_observation_status"] == "PREVIOUSLY_OBSERVED_UNNAMED" else "Unresolved"
    if genome and out["closest_named_reference"]:
        group = out["closest_named_reference"].split()[0] + "-like"  # genus of the closest named genome, not an assignment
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
