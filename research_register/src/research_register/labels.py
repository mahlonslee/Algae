"""Catalogue labels (adopted 2026-12-18 from review round 4).

Three separate fields per bin plus an evidence grade, derived from the register:
- taxonomic_placement: where the bin belongs (text from the best placement evidence)
- reference_observation_status: PREVIOUSLY_OBSERVED_NAMED | PREVIOUSLY_OBSERVED_UNNAMED | NOT_OBSERVED | UNKNOWN
- species_assignment_status: PROBABLE_NAMED_SPECIES | NAMED_SPECIES_CANDIDATE | SPECIES_UNRESOLVED | REFERENCE_INSUFFICIENT
- evidence_grade: E0 UNRESOLVED, E1 TAXONOMIC_PLACEMENT, E2 NAMED_SPECIES_CANDIDATE, E3 PROBABLE_NAMED_SPECIES,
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
                "reference_observation_status", "species_assignment_status", "basis"]
GRADES = {"E0": "UNRESOLVED", "E1": "TAXONOMIC_PLACEMENT", "E2": "NAMED_SPECIES_CANDIDATE",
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
                   species_assignment_status="NAMED_SPECIES_CANDIDATE",
                   basis=f"genome ANI to named genome ({kv.get('ani_organism')}, ANI {kv.get('ani')}, AF {kv.get('ani_af')}); "
                         "E3 gates: ANI+query AF yes, completeness ?, reference AF ?, competing species ?, validation no")
    elif verdict in ("known_species", "known_species_no_genome"):
        why = "two named species within ANI 95 (open conflict)" if conflict else (basis_txt or "marker match")
        lab.update(evidence_grade="E2", reference_observation_status="PREVIOUSLY_OBSERVED_NAMED",
                   species_assignment_status="NAMED_SPECIES_CANDIDATE",
                   basis=f"closest named reference only: {why}; marker-only matches are capped at E2")
    elif verdict == "previously_observed_unnamed":
        lab.update(evidence_grade="E1", reference_observation_status="PREVIOUSLY_OBSERVED_UNNAMED",
                   species_assignment_status="SPECIES_UNRESOLVED", basis="near-identical match to an unnamed reference lineage")
    else:  # unresolved, candidate_* (never asserted as novel automatically)
        g = "E1" if placement else "E0"
        lab.update(evidence_grade=g, reference_observation_status="UNKNOWN",
                   species_assignment_status="SPECIES_UNRESOLVED" if placement else "REFERENCE_INSUFFICIENT",
                   basis=f"verdict {verdict}; placement only" if placement else f"verdict {verdict}; no supported placement")
    return lab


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
