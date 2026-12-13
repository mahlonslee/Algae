"""End-to-end tests with BLAST+, MAFFT and FastTree on real public markers.

Skipped when the tools are not installed. Work folders deliberately contain
spaces, as "C:\\LLM Projects\\..." does on the Windows PC.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pytest

from algae_markers.cli import main as cli_main
from algae_markers.extract import extract_bin
from algae_markers.fasta import read_fasta, translate
from algae_markers.pipeline import run_pipeline
from algae_markers.refdb import build_refset, iter_lineage_fasta, iter_pr2, load_refsets
from algae_markers.tools import Toolbox
from synth import DATA, INTRON_LEN, make_bins, markers

TOOLS = Toolbox()
pytestmark = pytest.mark.skipif(
    not TOOLS.available("blastn", "tblastn", "makeblastdb", "mafft", "fasttree"),
    reason="BLAST+, MAFFT and FastTree are needed for integration tests",
)

LOG = lambda *_: None  # noqa: E731


def _build_refs(folder: Path, exclude=()) -> Path:
    # Backbone of one sequence per division keeps the one-off alignment small.
    for m in ("18S", "16S_plastid"):
        build_refset(folder / m, m, iter_pr2(DATA / "pr2_mini.fasta.gz", m, exclude_taxa=exclude), TOOLS,
                     "pr2_mini", min_length=1200, backbone_rank="division", log=LOG)
    # rbcL reference without a backbone alignment exercises the other path.
    build_refset(folder / "rbcL", "rbcL", iter_lineage_fasta(DATA / "rbcl_swissprot_lineage.fasta.gz"), TOOLS,
                 "swissprot back-translated", backbone_rank="division", align_backbone=False, log=LOG)
    return folder


@pytest.fixture(scope="module")
def workspace(tmp_path_factory) -> Path:
    root = tmp_path_factory.mktemp("algae markers") / "work space"
    make_bins(root / "my bins")
    return root


@pytest.fixture(scope="module")
def refs(workspace) -> Path:
    return _build_refs(workspace / "ref sets")


@pytest.fixture(scope="module")
def report(workspace, refs) -> dict:
    return run_pipeline([workspace / "my bins"], refs, workspace / "out", TOOLS, log=LOG)


def _by_marker(report, bin_name):
    return {p["marker"]: p for p in report["placements"] if p["locus_id"].startswith(bin_name + ":")}


# ------------------------------------------------------------------ extraction

def test_extracts_ostreococcus_markers(workspace):
    loci = extract_bin(workspace / "my bins" / "ostreococcus.fasta", TOOLS)
    kinds = sorted(l.seed_class for l in loci)
    assert kinds == ["16S_plastid", "18S_nuclear", "rbcL_plastid"]
    m = markers()
    by = {l.seed_class: l for l in loci}

    s18 = by["18S_nuclear"]
    assert s18.contig == "nuc_contig_1" and s18.strand == "+"
    assert len(s18.introns) == 1 and abs(s18.introns[0] - INTRON_LEN) <= 40
    true18 = m["Ostreococcus_tauri_18S"]
    # Intron removed: the gene's middle is contiguous again in the extract.
    assert true18[800:1000] in s18.sequence
    assert abs(len(s18.sequence) - len(true18)) <= 60

    s16 = by["16S_plastid"]
    assert s16.strand == "-" and s16.sequence in m["Ostreococcus_tauri_16S_plastid"]
    assert len(s16.sequence) >= 0.98 * len(m["Ostreococcus_tauri_16S_plastid"])
    assert not s16.partial

    rbcl = by["rbcL_plastid"]
    prot = next(iter(read_fasta(DATA / "rbcl_query.faa")))[1]
    assert translate(rbcl.sequence).rstrip("*") == prot
    assert rbcl.internal_stops == 0


def test_extracts_nannochloropsis_markers(workspace):
    loci = extract_bin(workspace / "my bins" / "nannochloropsis.fa", TOOLS)
    by = {l.seed_class: l for l in loci}
    assert set(by) == {"18S_nuclear", "16S_plastid"}
    assert by["18S_nuclear"].strand == "-"
    # Exact gene, possibly missing a few bases past the seed's own ends.
    true18 = markers()["Nannochloropsis_oceanica_18S"]
    assert by["18S_nuclear"].sequence in true18
    assert len(by["18S_nuclear"].sequence) >= 0.98 * len(true18)
    assert by["16S_plastid"].partial and by["16S_plastid"].touches_contig_end
    assert by["16S_plastid"].contig == "NODE_2_plastid"


def test_empty_bin_has_no_markers(workspace):
    assert extract_bin(workspace / "my bins" / "empty_bin.fasta", TOOLS) == []


# ------------------------------------------------------------------ placement

def test_ostreococcus_named_and_placed(report):
    p = _by_marker(report, "ostreococcus")
    p18 = p["18S"]
    assert p18["best_identity"] >= 99.0 and p18["novelty"] == "known_species"
    assert p18["blast_lineage"].split(";")[7] == "Ostreococcus"
    assert "Mamiellophyceae" in p18["tree_lineage"]
    assert Path(p18["tree_file"]).exists()

    p16 = p["16S_plastid"]
    assert p16["blast_lineage"].split(";")[4] == "Mamiellophyceae"

    # No Ostreococcus rbcL among the references: expect a green-algal placement.
    pr = p["rbcL"]
    assert pr["blast_lineage"].split(";")[2] == "Chlorophyta"
    assert pr["novelty"] != "known_species"


def test_nannochloropsis_named_and_placed(report):
    p = _by_marker(report, "nannochloropsis")
    assert p["18S"]["novelty"] == "known_species"
    assert p["18S"]["blast_lineage"].split(";")[4] == "Eustigmatophyceae"
    assert "Eustigmatophyceae" in p["18S"]["tree_lineage"]
    assert p["16S_plastid"]["blast_lineage"].split(";")[7] == "Nannochloropsis"


def test_bin_summaries(report, workspace):
    bins = {b["bin"]: b for b in report["bins"]}
    assert set(bins) == {"ostreococcus", "nannochloropsis", "empty_bin"}
    assert bins["nannochloropsis"]["photosynthetic_evidence"]
    assert "Eustigmatophyceae" in bins["nannochloropsis"]["nuclear_lineage"]
    assert bins["empty_bin"]["flags"] == ["no_markers_found"]
    rows = list(csv.DictReader(open(workspace / "out" / "bins.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(rows) == 3
    assert (workspace / "out" / "loci.fasta").exists() and (workspace / "out" / "report.json").exists()


def test_leave_genus_out_is_not_known_species(workspace):
    """With Ostreococcus removed from the references, its 18S must not be called
    a known species, and must still land in Mamiellophyceae."""
    refs = _build_refs(workspace / "refs no Ostreococcus", exclude=["Ostreococcus"])
    one = load_refsets(refs)
    rep = run_pipeline([workspace / "my bins" / "ostreococcus.fasta"], None, workspace / "out loo", TOOLS,
                       refsets={"18S": one["18S"]}, log=LOG)
    p18 = _by_marker(rep, "ostreococcus")["18S"]
    # Bathycoccus (same family) is still in the references, so the right call
    # is new genus. The calibrated green-algal cut-offs call it new order:
    # O. tauri's 18S is unusually divergent, and 95.7% to the nearest
    # Mamiellales is lower than 90% of green-algal same-family pairs. This is
    # the documented ~8% of calls that are two steps too novel (README,
    # "Novelty thresholds"); the tree still puts it next to Bathycoccus.
    assert p18["novelty"] in {"new_species_candidate", "new_genus_candidate", "new_family_candidate",
                              "new_order_candidate"}
    assert p18["novelty"] != "known_species"
    assert "Ostreococcus" not in p18["best_ref_lineage"]
    assert p18["blast_lineage"].split(";")[4] == "Mamiellophyceae"
    assert p18["tree_lineage"].split(";")[4] == "Mamiellophyceae"


# ------------------------------------------------------------------ CLI

def test_cli_check_and_run(workspace, refs, capsys):
    assert cli_main(["check"]) == 0
    out = workspace / "cli out"
    assert cli_main(["run", str(workspace / "my bins" / "nannochloropsis.fa"), "--refs", str(refs),
                     "--out", str(out), "--tree", "none"]) == 0
    assert "nannochloropsis" in capsys.readouterr().out
    rows = list(csv.DictReader(open(out / "placements.tsv", encoding="utf-8"), delimiter="\t"))
    assert {r["marker"] for r in rows} == {"18S", "16S_plastid"}
    assert all(r["tree_lineage"] == "" for r in rows)
