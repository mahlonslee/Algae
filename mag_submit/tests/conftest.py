"""A small synthetic pilot: shortlist, pilot.toml, report/pilot_bins.tsv and archived euk_qc output.

The column lists come from the real packages (pilot_runner's report writer and euk_qc's summary
writer), so a renamed column there breaks a test here."""

from __future__ import annotations

import csv
import random
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
for sub in ("mag_submit/src", "pilot_runner/src", "euk_qc/src", "genome_ani/src"):
    p = str(REPO / sub)
    if p not in sys.path:
        sys.path.insert(0, p)

from pilot_runner.results import BIN_COLUMNS  # noqa: E402
from euk_qc.cli import SUMMARY_COLUMNS  # noqa: E402

GENOME_ANI_SRC = REPO / "genome_ani" / "src"

SHORTLIST_COLUMNS = ["rank", "acc", "slice", "bioproject", "sra_study", "biosample", "organism", "habitat",
                     "source", "lat_lon", "country", "platform", "librarylayout", "gbp_total", "dominant_genus"]


def rand_seq(n: int, rng: random.Random, gc: float = 0.5) -> str:
    w = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choices("ACGT", weights=w, k=n))


def mutate(seq: str, rate: float, rng: random.Random) -> str:
    s = list(seq)
    for i in range(len(s)):
        if rng.random() < rate:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)


def write_fasta(path: Path, contigs: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="\n") as fh:
        for h, s in contigs:
            fh.write(f">{h}\n")
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


def split(seq: str, size: int, prefix: str) -> list[tuple[str, str]]:
    return [(f"{prefix}_{i // size + 1} depth=40", seq[i:i + size]) for i in range(0, len(seq), size)]


def bin_row(job, bin_name, **kw) -> dict:
    r = {c: "" for c in BIN_COLUMNS}
    r.update({"job": job, "bin": bin_name, "kind": "nuclear_bin", "tier": "HQ", "alga_call": "alga",
              "completeness": "95.0", "contamination": "1.0", "call": "new_species", "algal": "yes",
              "novelty": "new_species", "novel_candidate": "yes", "ani_call": "no_close_genome",
              "first_genome": "yes", "nuclear_taxon": "Trebouxiophyceae / Chlorella",
              "qc_lineage": "Eukaryota;Viridiplantae;Chlorophyta;Trebouxiophyceae"})
    r.update(kw)
    r["qc_tier"] = kw.get("qc_tier", r["tier"])     # euk_qc's tier; the report may raise `tier`
    return r


class Pilot:
    """Builder for one synthetic pilot under tmp."""

    def __init__(self, root: Path):
        self.root = root
        self.data = root / "data"
        self.rng = random.Random(7)
        self.bins: list[dict] = []
        self.shortlist: list[dict] = []
        self.coassembly: list[tuple[str, list[str]]] = []
        self.genomes: dict[str, str] = {}

    def run(self, acc, habitat="marine_plankton", slice_="A_coverage_ready", **kw):
        r = {"rank": str(len(self.shortlist) + 1), "acc": acc, "slice": slice_, "bioproject": "PRJNA100",
             "sra_study": "SRP100", "biosample": f"SAMN{acc[3:]}", "organism": "marine metagenome",
             "habitat": habitat, "source": "surface seawater", "lat_lon": "44.7986 N 110.7207 W",
             "country": "USA", "platform": "ILLUMINA", "librarylayout": "PAIRED", "gbp_total": "20",
             "dominant_genus": "Chlorella"}
        r.update(kw)
        self.shortlist.append(r)
        return r

    def genome(self, name: str, n: int = 300_000) -> str:
        if name not in self.genomes:
            self.genomes[name] = rand_seq(n, self.rng)
        return self.genomes[name]

    def add_bin(self, job, bin_name, seq: str, *, qc_extra=None, plastid=None, mito=None, lineage=None,
                depth="42.5", rrna="18S,28S", **row):
        eq = self.data / "results" / job / "qc" / "euk_qc"
        write_fasta(eq / f"{bin_name}.nuclear.fa", split(seq, 20_000, f"{bin_name}_ctg"))
        if plastid:
            write_fasta(eq / f"{bin_name}.plastid.fa", plastid)
        if mito:
            write_fasta(eq / f"{bin_name}.mitochondrion.fa", mito)
        r = bin_row(job, bin_name, **row)
        self.bins.append(r)
        q = {c: "" for c in SUMMARY_COLUMNS}
        q.update({"bin": bin_name, "tier": r["tier"], "completeness": r["completeness"],
                  "duplication_effective": r["contamination"], "nuclear_depth": depth, "nuclear_rrna": rrna})
        q.update(qc_extra or {})
        self._append(eq / "summary.tsv", SUMMARY_COLUMNS, q)
        pl = self.data / "results" / job / "placement" / "bins.tsv"
        self._append(pl, ["bin", "nuclear_lineage", "plastid_lineage"],
                     {"bin": bin_name, "nuclear_lineage": lineage if lineage is not None else
                      "Eukaryota;Archaeplastida;Chlorophyta;Chlorophyta_X;Trebouxiophyceae;Chlorellales;"
                      "Chlorellaceae;Chlorella;Chlorella_sp.", "plastid_lineage": ""})
        return r

    @staticmethod
    def _append(path: Path, cols, row):
        path.parent.mkdir(parents=True, exist_ok=True)
        new = not path.exists()
        with open(path, "a", newline="") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
            if new:
                w.writeheader()
            w.writerow(row)

    def write(self, **select) -> Path:
        sl = self.root / "shortlist.csv"
        with open(sl, "w", newline="") as fh:
            w = csv.DictWriter(fh, SHORTLIST_COLUMNS, extrasaction="ignore")
            w.writeheader()
            w.writerows(self.shortlist)
        pt = self.root / "pilot.toml"
        lines = ["[paths]", f"shortlist = '{sl}'", f"data = '{self.data}'"]
        for name, runs in self.coassembly:
            lines += ["[[coassembly]]", f"name = '{name}'", "runs = [" + ", ".join(f"'{r}'" for r in runs) + "]"]
        pt.write_text("\n".join(lines) + "\n")
        rep = self.data / "report" / "pilot_bins.tsv"
        rep.parent.mkdir(parents=True, exist_ok=True)
        with open(rep, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.DictWriter(fh, BIN_COLUMNS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(self.bins)
        st = self.root / "submission.toml"
        sel = {"dereplicate": "biome"}
        sel.update(select)

        def tv(v):
            if isinstance(v, bool):
                return "true" if v else "false"
            if isinstance(v, (int, float)):
                return str(v)
            if isinstance(v, list):
                return "[" + ", ".join(tv(x) for x in v) + "]"
            return f"'{v}'"
        st.write_text("\n".join(["[paths]", f"pilot_config = '{pt}'", f"genome_ani_src = '{GENOME_ANI_SRC}'",
                                 "[project]", "ncbi_bioproject = 'PRJNA999'", "ena_study = 'PRJEB999'",
                                 "[methods]", "assembly_software_version = '0.3'",
                                 "[select]"] + [f"{k} = {tv(v)}" for k, v in sel.items()]) + "\n")
        return st


@pytest.fixture
def pilot(tmp_path):
    return Pilot(tmp_path)
