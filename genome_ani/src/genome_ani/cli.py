"""Command line: python -m genome_ani <command> ..."""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

from . import __version__
from .catalog import (API, CYANIDIALES_REPS, DEFAULT_TAXA, PACKAGED_LISTS, FetchError, add_local, build_catalog, check_sketches,
                      download_genome, extend_catalog, fetch, find_fasta, genus_left_out, ncbi_flags)
from .db import DEFAULT_INDEX_SCALED, Database, build_index, sketch_dir, write_tsv
from .kmers import DEFAULT_K, DEFAULT_SCALED
from .search import (BIN_COLUMNS, DEFAULT_CANDIDATES, DEFAULT_MIN_AF, DEFAULT_MIN_ANI, DEFAULT_MIN_ASSESSED_PCT,
                     DEFAULT_MIN_SCREEN_HITS, DEFAULT_MIN_WINDOW_HITS, DEFAULT_WINDOW, HIT_COLUMNS, result_rows, search)
from .skani_check import DEFAULT_COMPRESSION as SKANI_COMPRESSION
from .skani_check import DEFAULT_FLAGS as SKANI_DEFAULT_FLAGS
from .skani_check import DEFAULT_MAX_REFS as SKANI_MAX_REFS
from .skani_check import skani_check


def _parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="genome_ani", description=(
        "Genome-level novelty check: is a bin a species that already has a published genome? "
        "Windowed k-mer ANI against a catalog of algal genomes (pure Python, runs on Windows)."))
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("catalog", help="list the algal genomes in NCBI and pick one per species")
    c.add_argument("--db", required=True, type=Path, help="database folder (created)")
    c.add_argument("--taxon", action="append", default=None,
                   help="NCBI taxon name or id to include; repeat. Default: the algal groups "
                        + ", ".join(DEFAULT_TAXA))
    c.add_argument("--add-taxon", action="append", default=[],
                   help="a taxon to include on top of the default groups (e.g. a heterotrophic protist group)")
    c.add_argument("--all-assemblies", action="store_true", help="keep every assembly, not one per species")
    c.add_argument("--exclude-atypical", action="store_true",
                   help="leave out assemblies NCBI flags as atypical (this drops many MAGs)")
    c.add_argument("--max-genome-gb", type=float, default=10.0,
                   help="skip assemblies larger than this (default 10 Gb; 0 = no limit)")
    c.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"),
                   help="NCBI API key (or set NCBI_API_KEY): allows more requests a second")
    c.add_argument("--extend", action="append", default=[], metavar="FILE",
                   help="after building, add the assemblies listed in FILE as the extend command does; "
                        "repeat, or give the word 'default' for the packaged Cyanidiales list or 'named-species' "
                        "for the packaged list of other names that cover several species")
    c.add_argument("--api", default=API, help=argparse.SUPPRESS)

    e = sub.add_parser("extend", help="add listed assemblies to the catalog, on top of one per species name",
                       description=(
                           "Add listed assemblies to catalog.tsv. The default list holds one representative per 95% ANI "
                           "group of the Cyanidiales (red algae), where one NCBI species name covers several species. "
                           "An assembly already in the catalog (the same accession, another version, or its RefSeq or "
                           "GenBank copy) is skipped and keeps the name it has, because its sketch already carries that "
                           "name. Run fetch afterwards. Running catalog again writes a new catalog.tsv, so run extend "
                           "again after it (or use catalog --extend)."))
    e.add_argument("--db", required=True, type=Path, help="database folder with catalog.tsv")
    e.add_argument("--accessions", action="append", default=[], type=Path, metavar="FILE",
                   help="TSV with a column accession and, optionally, organism (the name to give the genome), "
                        "ani_group and note; lines starting with # are skipped; repeat for more files. "
                        f"Default: the packaged list {CYANIDIALES_REPS.name}. The word named-species gives the "
                        "packaged list of other names that cover several species")
    e.add_argument("--group", default="Rhodophyta",
                   help="group for assemblies that are not in catalog_all.tsv (default Rhodophyta)")
    e.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"),
                   help="NCBI API key (or set NCBI_API_KEY)")
    e.add_argument("--api", default=API, help=argparse.SUPPRESS)

    f = sub.add_parser("fetch", help="download and sketch the catalog's genomes (resumable)")
    f.add_argument("--db", required=True, type=Path)
    f.add_argument("--threads", type=int, default=8, help="genomes sketched at once (default 8)")
    f.add_argument("--downloads", type=int, default=3, help="downloads at once (default 3)")
    f.add_argument("--limit", type=int, default=0, help="fetch at most this many now (0 = all)")
    f.add_argument("--keep-downloads", type=Path, default=None,
                   help="keep the downloaded zips in this folder (default: deleted once sketched)")
    f.add_argument("--download-dir", type=Path, default=None,
                   help="scratch folder for the zips while they are sketched, deleted after (default: "
                        "DB/downloads); on the PC use the X: scratch drive")
    f.add_argument("--k", type=int, default=DEFAULT_K, help=argparse.SUPPRESS)
    f.add_argument("--scaled", type=int, default=DEFAULT_SCALED,
                   help=f"keep 1 k-mer in this many (default {DEFAULT_SCALED})")
    f.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    f.add_argument("--api", default=API, help=argparse.SUPPRESS)
    f.add_argument("--max-sketch-gb", type=float, default=15.0,
                   help="Gb of genome sketched at once, to bound RAM (about 0.35 GB per Gb; default 15)")
    f.add_argument("--no-index", action="store_true", help="do not rebuild the index afterwards")

    a = sub.add_parser("add", help="sketch local genome FASTA files (PhycoCosm, Tara MAGs, ...)")
    a.add_argument("--db", required=True, type=Path)
    a.add_argument("--fasta", nargs="+", required=True, type=Path, help="files or folders, one genome per file")
    a.add_argument("--table", type=Path, help="TSV with columns path, id, organism, group, source")
    a.add_argument("--group", default="", help="group for files not in --table")
    a.add_argument("--source", default="local", help="source label for files not in --table")
    a.add_argument("--threads", type=int, default=8)
    a.add_argument("--replace", action="store_true", help="sketch again genomes already in the database")
    a.add_argument("--k", type=int, default=DEFAULT_K, help=argparse.SUPPRESS)
    a.add_argument("--scaled", type=int, default=DEFAULT_SCALED)
    a.add_argument("--no-index", action="store_true")

    i = sub.add_parser("index", help="(re)build the search index from the sketches")
    i.add_argument("--db", required=True, type=Path)
    i.add_argument("--index-scaled", type=int, default=DEFAULT_INDEX_SCALED,
                   help=f"index keeps 1 k-mer in this many (default {DEFAULT_INDEX_SCALED})")

    n = sub.add_parser("info", help="what is in a database")
    n.add_argument("--db", required=True, type=Path)

    s = sub.add_parser("search", help="compare bins with the database")
    s.add_argument("--db", required=True, type=Path)
    s.add_argument("--bins", nargs="+", required=True, type=Path, help="bin FASTA files or folders")
    s.add_argument("--out", required=True, type=Path, help="output folder: ani.tsv, ani_hits.tsv, params.json")
    s.add_argument("--threads", type=int, default=4)
    s.add_argument("--min-ani", type=float, default=DEFAULT_MIN_ANI)
    s.add_argument("--min-af", type=float, default=DEFAULT_MIN_AF, help="aligned fraction of the bin, %%")
    s.add_argument("--min-assessed-pct", type=float, default=DEFAULT_MIN_ASSESSED_PCT,
                   help="share of the bin's bp in assessable windows below which the call is not_assessed, %%")
    s.add_argument("--window", type=int, default=DEFAULT_WINDOW)
    s.add_argument("--candidates", type=int, default=DEFAULT_CANDIDATES,
                   help="reference genomes compared in detail per bin")
    s.add_argument("--min-screen-hits", type=int, default=DEFAULT_MIN_SCREEN_HITS)
    s.add_argument("--min-window-hits", type=int, default=DEFAULT_MIN_WINDOW_HITS)

    k = sub.add_parser("skani-check", help="second opinion from pyskani on bins near the species line "
                       "(adds skani_check.tsv beside ani.tsv; changes no call)")
    k.add_argument("--ani-dir", required=True, type=Path, help="a search --out folder (ani.tsv, ani_hits.tsv)")
    k.add_argument("--bins", nargs="+", required=True, type=Path, help="the same bin FASTA files or folders")
    k.add_argument("--genomes-dir", required=True, type=Path,
                   help="where reference genomes are kept: NCBI ones are downloaded here once and reused")
    k.add_argument("--flags", default=",".join(SKANI_DEFAULT_FLAGS),
                   help="re-measure bins carrying any of these ani.tsv flags (comma list)")
    k.add_argument("--all", action="store_true", help="re-measure every bin with a reference hit")
    k.add_argument("--max-refs", type=int, default=SKANI_MAX_REFS, help="references per bin, closest first")
    k.add_argument("--min-ani", type=float, default=DEFAULT_MIN_ANI)
    k.add_argument("--min-af", type=float, default=DEFAULT_MIN_AF)
    k.add_argument("--compression", type=int, default=SKANI_COMPRESSION, help="pyskani compression (default 125)")
    k.add_argument("--no-download", action="store_true", help="use only genomes already in --genomes-dir")
    k.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"))
    k.add_argument("--api", default=API, help=argparse.SUPPRESS)
    return p


def _log(msg: str) -> None:
    print(msg, flush=True)


def _reindex(db: Path) -> None:
    if not any(sketch_dir(db).glob("*.gsk")):
        return
    meta = build_index(db, index_scaled=_index_scale(db))
    _log(f"index: {meta['genomes']} genomes, {meta['values']} values")


def _index_scale(db: Path) -> int:
    try:
        return int(json.loads((Path(db) / "index.json").read_text(encoding="utf-8"))["index_scaled"])
    except (OSError, ValueError, KeyError):
        return DEFAULT_INDEX_SCALED


def _lists(names) -> list[Path]:
    return [PACKAGED_LISTS.get(str(x)) or Path(x) for x in names]


def _extend(db: Path, lists: list[Path], group: str, api_key, api: str) -> None:
    r = extend_catalog(db, lists or None, group=group, api_key=api_key, api=api)
    for e, row in r["present"]:
        _log(f"  {e['accession']}: already in the catalog as {row['id']} {row['organism']}")
    for row in r["added"]:
        _log(f"  added {row['id']} {row['organism']} ({row['chosen'][5:]}, {int(float(row['bp'] or 0)) / 1e6:.1f} Mb)")
    for acc in r["unknown"]:
        _log(f"  {acc}: not known to NCBI (check the accession)")
    _log(f"extend: {r['listed']} listed, {len(r['present'])} already in the catalog, {len(r['added'])} added "
         f"({r['added_gb']} Gb to fetch), {len(r['unknown'])} unknown")
    if r["added"]:
        _log(f"run: python -m genome_ani fetch --db {db}")


def main(argv=None) -> int:
    args = _parser().parse_args(argv)
    try:
        return _run(args)
    except (ValueError, OSError, FetchError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


def _run(args) -> int:
    if args.cmd == "catalog":
        taxa = (args.taxon or list(DEFAULT_TAXA)) + [t for t in args.add_taxon if t not in (args.taxon or DEFAULT_TAXA)]

        def prog(t, n, total):
            _log(f"  {t}: {n}" + (f" of {total}" if total else "") + " assemblies")
        s = build_catalog(args.db, taxa, api_key=args.api_key, api=args.api,
                          per_species=not args.all_assemblies, exclude_atypical=args.exclude_atypical,
                          max_gb=args.max_genome_gb, progress=prog)
        _log(f"{s['assemblies']} assemblies, {s['chosen']} chosen ({s['chosen_gb']} Gb to download and sketch)")
        for g, v in s["groups"].items():
            _log(f"  {g}: {v['genomes']} genomes, {v['gb']} Gb")
        if s["taxa_not_found"]:
            _log("not found in NCBI (check the name): " + ", ".join(s["taxa_not_found"]))
        _log(f"wrote {args.db / 'catalog.tsv'} (chosen) and catalog_all.tsv (everything, with the reason when not chosen)")
        if args.extend:
            _extend(args.db, _lists(args.extend),
                    "Rhodophyta", args.api_key, args.api)
        return 0
    if args.cmd == "extend":
        if not (args.db / "catalog.tsv").exists():
            raise ValueError(f"no catalog.tsv in {args.db}: run the catalog command first")
        _extend(args.db, _lists(args.accessions), args.group, args.api_key, args.api)
        return 0
    if args.cmd == "fetch":
        if not (args.db / "catalog.tsv").exists():
            raise ValueError(f"no catalog.tsv in {args.db}: run the catalog command first")
        r = fetch(args.db, threads=args.threads, downloads=args.downloads, api_key=args.api_key, api=args.api,
                  k=args.k, scaled=args.scaled, keep_downloads=args.keep_downloads, limit=args.limit,
                  max_sketch_gb=args.max_sketch_gb, download_dir=args.download_dir, log=_log)
        _log(f"fetched {r['fetched']}, failed {len(r['failed'])}"
             + (f" (listed in {args.db / 'fetch_failures.tsv'}; run fetch again to retry)" if r["failed"] else ""))
        if not args.no_index:
            _reindex(args.db)
        return 1 if r["failed"] else 0
    if args.cmd == "add":
        r = add_local(args.db, find_fasta(args.fasta), table=args.table, group=args.group, source=args.source,
                      threads=args.threads, k=args.k, scaled=args.scaled, replace=args.replace, log=_log)
        _log(f"added {r['added']}, already there {r['skipped_existing']}, failed {len(r['failed'])}")
        if not args.no_index:
            _reindex(args.db)
        return 1 if r["failed"] else 0
    if args.cmd == "index":
        probs = check_sketches(args.db)
        if probs:
            raise ValueError("; ".join(probs[:5]))
        meta = build_index(args.db, index_scaled=args.index_scaled)
        _log(json.dumps(meta, indent=1))
        return 0
    if args.cmd == "info":
        with Database(args.db) as db:
            _log(json.dumps(db.meta, indent=1))
            groups: dict[str, list] = {}
            for g in db.genomes:
                v = groups.setdefault(g.group or "(none)", [0, 0])
                v[0] += 1
                v[1] += g.bp
            for k, v in sorted(groups.items()):
                _log(f"  {k}: {v[0]} genomes, {v[1] / 1e9:.2f} Gb")
            n_sk = len(list(sketch_dir(args.db).glob("*.gsk")))
            if n_sk != len(db.genomes):
                _log(f"{n_sk} sketch files but {len(db.genomes)} genomes indexed: run the index command")
        return 0
    if args.cmd == "search":
        fastas = find_fasta(args.bins)
        if not fastas:
            raise ValueError("no FASTA files in " + " ".join(map(str, args.bins)))
        t0 = time.time()
        results = search(args.db, fastas, threads=args.threads, window=args.window,
                         candidates=args.candidates, min_screen_hits=args.min_screen_hits,
                         min_window_hits=args.min_window_hits, min_ani=args.min_ani, min_af=args.min_af,
                         min_assessed_pct=args.min_assessed_pct, progress=lambda name: _log(f"  {name}"))
        bins, hits = result_rows(results, ncbi_flags(args.db), genus_left_out(args.db))
        with Database(args.db) as db:
            meta = dict(db.meta)
        args.out.mkdir(parents=True, exist_ok=True)
        write_tsv(args.out / "ani.tsv", BIN_COLUMNS, bins)
        write_tsv(args.out / "ani_hits.tsv", HIT_COLUMNS, hits)
        params = {"db": str(args.db), "db_genomes": meta.get("genomes"), "db_built": meta.get("built"),
                  "k": meta.get("k"), "scaled": meta.get("scaled"), "index_scaled": meta.get("index_scaled"),
                  "min_ani": args.min_ani, "min_af": args.min_af,
                  "min_assessed_pct": args.min_assessed_pct, "window": args.window,
                  "candidates": args.candidates, "min_screen_hits": args.min_screen_hits,
                  "min_window_hits": args.min_window_hits, "seconds": round(time.time() - t0, 1),
                  "version": __version__}
        (args.out / "params.json").write_text(json.dumps(params, indent=1), encoding="utf-8")
        calls: dict[str, int] = {}
        for b in bins:
            calls[b["call"]] = calls.get(b["call"], 0) + 1
        _log(f"{len(bins)} bins: " + ", ".join(f"{v} {k}" for k, v in sorted(calls.items())))
        return 0
    if args.cmd == "skani-check":
        if args.max_refs < 1 or args.compression < 1:
            raise ValueError("--max-refs and --compression must be 1 or more")
        dl = None if args.no_download else (
            lambda acc, dest: download_genome(acc, dest, api_key=args.api_key, api=args.api))
        r = skani_check(args.ani_dir, find_fasta(args.bins), args.genomes_dir,
                        flags=[f.strip() for f in args.flags.split(",") if f.strip()], every=args.all,
                        max_refs=args.max_refs, min_ani=args.min_ani, min_af=args.min_af,
                        compression=args.compression, download=dl, log=_log)
        _log(f"skani-check: {r['checked']} bins re-measured: "
             + (", ".join(f"{v} {k}" for k, v in sorted(r["flags"].items())) or "none")
             + f" ({r['seconds']} s; ani.tsv unchanged)")
        return 0
    return 2
