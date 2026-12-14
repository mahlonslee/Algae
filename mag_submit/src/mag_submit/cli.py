"""python -m mag_submit {fetch-metadata,build} --config submission.toml"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

from .build import NCBI, ENA, build
from .config import ConfigError, load_config
from .metadata import (SOURCE_COLUMNS, Eutils, FetchError, fetch_biosamples, fetch_runinfo, merge_sources)
from .pilot import InputError, load_pilot, qc_tier
from .tables import read_tsv, write_tsv


def _parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="python -m mag_submit",
                                description="Prepare the pilot's algal MAGs for deposit at NCBI and ENA. "
                                            "Nothing is ever submitted.")
    sub = p.add_subparsers(dest="cmd", required=True)

    def common(s):
        s.add_argument("--config", type=Path, help="submission.toml")
        s.add_argument("--pilot-config", type=Path, help="the runner's pilot.toml (else [paths] pilot_config)")
        s.add_argument("--data", type=Path, help="the pilot's data folder (else from pilot.toml)")
        s.add_argument("--shortlist", type=Path, help="algae_pilot_shortlist.csv (else from pilot.toml)")
        s.add_argument("--report", type=Path, help="folder with pilot_bins.tsv (default <data>/report)")
        s.add_argument("--out", type=Path, help="package folder (default <data>/submission)")

    f = sub.add_parser("fetch-metadata", help="read the source runs' and BioSamples' metadata from NCBI "
                                              "into source_metadata.tsv (cells already filled are kept)")
    common(f)
    f.add_argument("--all-jobs", action="store_true", help="every job's runs, not only those with HQ/MQ bins")
    f.add_argument("--refresh", action="store_true", help="replace rows instead of only filling empty cells")
    f.add_argument("--api-key", help="NCBI API key (or NCBI_API_KEY)")

    b = sub.add_parser("build", help="choose, check and write the package")
    common(b)
    b.add_argument("--dry-run", action="store_true", help="all tables and checks, but no FASTA copies")
    return p


def _load(args):
    cfg = load_config(args.config, pilot_config=args.pilot_config, data=args.data, shortlist=args.shortlist,
                      report=args.report, out=args.out)
    pilot = load_pilot(cfg.path("pilot_config"), cfg.path("data"), cfg.path("shortlist"), cfg.path("report"))
    return cfg, pilot


def main(argv=None) -> int:
    args = _parser().parse_args(argv)
    try:
        cfg, pilot = _load(args)
        if args.cmd == "fetch-metadata":
            return _fetch(args, cfg, pilot)
        return _build(args, cfg, pilot)
    except (ConfigError, InputError, FetchError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


def _fetch(args, cfg, pilot) -> int:
    out = cfg.path("out") or pilot.data / "submission"
    tiers = set(cfg.select["tiers"])
    if args.all_jobs:
        jobs = list(pilot.jobs.values())
    else:
        names = {r["job"] for r in pilot.bins() if r.get("kind") == "nuclear_bin" and qc_tier(r) in tiers}
        jobs = [pilot.jobs[n] for n in sorted(names) if n in pilot.jobs]
    runs = sorted({r for j in jobs for r in j.runs})
    if not runs:
        print("no runs to look up (no HQ or MQ bins in the report yet; --all-jobs looks up every job)")
        return 0
    eu = Eutils(cfg.raw["fetch"]["eutils"], args.api_key or cfg.raw["fetch"]["api_key"]
                or os.environ.get("NCBI_API_KEY") or None)
    print(f"looking up {len(runs)} runs at NCBI ...")
    info = fetch_runinfo(eu, runs)
    sl = {}
    for j in pilot.jobs.values():
        for r, row in j.run_rows.items():
            if row:
                sl[r] = row
    biosamples = {r: (info.get(r, {}).get("BioSample") or sl.get(r, {}).get("biosample", "")) for r in runs}
    print(f"looking up {len(set(biosamples.values()) - {''})} BioSamples ...")
    bs = fetch_biosamples(eu, list(biosamples.values()))
    rows = []
    for r in runs:
        ri = info.get(r, {})
        acc = biosamples[r]
        b = bs.get(acc, {})
        notes = []
        if not ri:
            notes.append("run not found at NCBI")
        if acc and not b:
            notes.append("BioSample not found")
        rows.append({
            "run": r, "biosample": acc, "bioproject": ri.get("BioProject") or sl.get(r, {}).get("bioproject", ""),
            "source_organism": b.get("source_organism") or ri.get("ScientificName", ""),
            "platform": ri.get("Platform", ""), "instrument_model": ri.get("Model", ""),
            "library_layout": ri.get("LibraryLayout", ""),
            **{k: b.get(k, "") for k in ("collection_date", "geo_loc_name", "lat_lon", "depth", "isolation_source",
                                         "env_broad_scale", "env_local_scale", "env_medium", "host")},
            "fetched": "yes" if b else "", "notes": "; ".join(notes),
        })
    path = out / "source_metadata.tsv"
    merged = merge_sources(read_tsv(path), rows, refresh=args.refresh)
    write_tsv(path, SOURCE_COLUMNS, merged)
    found = sum(1 for r in rows if r["fetched"])
    print(f"{path}: {len(merged)} runs, {found} of {len(rows)} with BioSample metadata. "
          "Edit it to correct a value; fetching again only fills empty cells.")
    return 0


def _build(args, cfg, pilot) -> int:
    res = build(cfg, pilot, write_fasta=not args.dry_run)
    inc = sum(1 for m in res.mags if m.status == "include")
    hold = sum(1 for m in res.mags if m.status == "hold")
    print(f"{res.out}")
    print(f"  taken {inc}, held for review {hold}, left out {sum(1 for m in res.mags if m.status == 'skip')}")
    print(f"  ready for NCBI: {len(res.ncbi)}   ready for ENA: {len(res.ena)}")
    todo = sum(1 for m in res.mags if m.status == "include" and (m.warned(NCBI) or m.warned(ENA)))
    if todo:
        print(f"  {todo} MAGs have items to finish before upload: see SUMMARY.md and checks.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
