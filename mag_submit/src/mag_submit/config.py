"""submission.toml: where the pilot is, who submits, how the genomes were made, and which to take."""

from __future__ import annotations

import copy
import os
import tomllib
from dataclasses import dataclass
from pathlib import Path

DEFAULTS: dict = {
    "paths": {
        "pilot_config": "",      # the runner's pilot.toml: data folder, shortlist and co-assemblies come from it
        "data": "",              # or give the data folder ...
        "shortlist": "",         # ... and the shortlist directly
        "report": "",            # default: the pilot's report folder (<data>\report)
        "out": "",               # default <data>\submission
        "genome_ani_src": "",    # folder holding genome_ani (...\genome_ani\src) if not pip-installed: for dereplication
    },
    "project": {
        "isolate_prefix": "ALGMAG",   # isolate names: ALGMAG0001, ... (stable: kept in isolates.tsv)
        "ncbi_bioproject": "",        # your own NCBI BioProject for the MAGs (PRJNA...), once registered
        "ena_study": "",              # your ENA study (PRJEB... or ERP...), once registered
        "center_name": "",            # ENA broker accounts only
        "title": "Eukaryotic algal genomes reconstructed from public metagenomes",
        "third_party": True,          # the reads were sequenced by others (every pilot run is public SRA data)
    },
    "methods": {
        "assembly_software": "bm-graph",
        "assembly_software_version": "",
        "binning_software": "opus_onephase",
        "binning_software_version": "",
        "binning_parameters": "--algae --no-uemb",
        "completeness_software": "euk_qc with BUSCO odb12 lineage marker sets",
        "taxonomic_identity_marker": "multi-marker approach",
        "taxonomy_note": "18S rRNA gene and plastid rbcL / 16S rRNA gene placement against PR2; "
                         "whole-genome ANI against published algal genomes",
    },
    "select": {
        "tiers": ["HQ", "MQ"],             # euk_qc tiers considered at all
        "ncbi_min_completeness": 90.0,     # NCBI's WGS FAQ: MAGs at least 90% complete
        "ncbi_max_contamination": 5.0,
        "ena_min_completeness": 50.0,      # MIMAG medium quality
        "ena_max_contamination": 10.0,
        "min_genome_bp": 100_000,          # NCBI: MAGs of at least 100,000 nt
        "min_contig_bp": 200,              # NCBI: no sequence under 200 bp
        "include_known_species": False,    # bins of a species that already has a published genome (ANI >= 95)
        "include_review": False,           # bins the report lists for review; or approve them one by one:
        "approve": [],                     # ["SRR123:bin.7", ...] taken even though flagged for review
        "exclude": [],                     # ["SRR123:bin.7", ...] never taken
        "exclude_slices": ["E_positive_control"],
        "organelles": True,                # in-bin plastid and mitochondrion contigs go in, labelled
        "paired_organelles": False,        # also the organelles the pilot paired with a bin from outside it
        "dereplicate": "biome",            # one MAG per species per habitat (ENA's rule); "all", or "none"
        "derep_min_ani": 95.0,
        "derep_min_af": 25.0,
        # also report which MAGs group together at these ANI lines (same AF); selection still uses
        # derep_min_ani. 98% is Delmont et al. 2022's line for eukaryotic MAGs; no eukaryote
        # species ANI standard exists, so both are reported.
        "derep_report_ani": [98.0],
    },
    "fetch": {
        "eutils": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils",
        "api_key": "",                     # or the NCBI_API_KEY variable
    },
    "habitat_env": {},                     # [habitat_env.marine_plankton] env_local_scale = "...": your own defaults
}


class ConfigError(ValueError):
    pass


def _merge(base: dict, over: dict, where: str = "") -> dict:
    out = copy.deepcopy(base)
    for k, v in over.items():
        if k not in base and where not in ("habitat_env",) and not where.startswith("habitat_env."):
            raise ConfigError(f"unknown setting [{where}] {k}" if where else f"unknown section [{k}]")
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            out[k] = _merge(base[k], v, f"{where}.{k}" if where else k)
        else:
            out[k] = v
    return out


@dataclass
class Config:
    raw: dict
    file: Path | None

    def path(self, key: str) -> Path | None:
        v = self.raw["paths"].get(key) or ""
        if not v:
            return None
        p = Path(os.path.expandvars(os.path.expanduser(v)))
        if not p.is_absolute() and self.file is not None:
            p = self.file.parent / p
        return p

    @property
    def project(self) -> dict:
        return self.raw["project"]

    @property
    def methods(self) -> dict:
        return self.raw["methods"]

    @property
    def select(self) -> dict:
        return self.raw["select"]


def load_config(path: Path | None, **paths) -> Config:
    raw: dict = {}
    if path is not None:
        if not path.is_file():
            raise ConfigError(f"{path} not found")
        with open(path, "rb") as fh:
            try:
                raw = tomllib.load(fh)
            except tomllib.TOMLDecodeError as exc:
                raise ConfigError(f"{path}: {exc}") from None
    cfg = _merge(DEFAULTS, raw)
    for k, v in paths.items():
        if v:   # from the command line: relative to the current folder, not to submission.toml
            cfg["paths"][k] = str(Path(v).resolve())
    s = cfg["select"]
    if s["dereplicate"] not in ("biome", "all", "none"):
        raise ConfigError("[select] dereplicate must be \"biome\", \"all\" or \"none\"")
    for k in ("ncbi_min_completeness", "ncbi_max_contamination", "ena_min_completeness",
              "ena_max_contamination", "derep_min_ani", "derep_min_af"):
        if not isinstance(s[k], (int, float)):
            raise ConfigError(f"[select] {k} must be a number")
    if not isinstance(s["derep_report_ani"], list) or not all(
            isinstance(x, (int, float)) and not isinstance(x, bool) and 0 < x <= 100 for x in s["derep_report_ani"]):
        raise ConfigError("[select] derep_report_ani must be a list of ANI percentages")
    for k in ("approve", "exclude", "exclude_slices", "tiers"):
        if not isinstance(s[k], list):
            raise ConfigError(f"[select] {k} must be a list")
    return Config(cfg, path)
