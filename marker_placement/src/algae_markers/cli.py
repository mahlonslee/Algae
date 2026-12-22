"""Command line: python -m algae_markers <command> ...

  check            report which external tools are found
  build-ref        build 18S and plastid 16S references from a PR2 FASTA
  build-rbcl-ncbi  build the rbcL reference from NCBI GenBank
  build-ref-fasta  build any marker reference from a FASTA with lineages
  extract          find marker genes in bins (no references needed)
  run              extract, name, call novelty and place on trees
  calibrate        measure the novelty thresholds by leave-one-taxon-out tests
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .extract import ExtractParams, extract_bin, write_loci
from .ncbi import DEFAULT_QUERY, NcbiClient, fetch_rbcl, write_lineage_fasta
from .pipeline import find_bins, run_pipeline
from .place import PlaceParams
from .refdb import MARKERS, PR2_SELECT, build_refset, iter_lineage_fasta, iter_pr2
from .taxonomy import thresholds_from_dict
from .tools import TOOL_CANDIDATES, Toolbox, ToolError


def _thresholds(marker: str, path: Path | None) -> dict:
    """build_refset keyword arguments for a --thresholds JSON (or the defaults)."""
    if path is None:
        return {"thresholds": None, "group_thresholds": None}
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    pooled, by_group = thresholds_from_dict(data.get(marker, data))
    return {"thresholds": pooled, "group_thresholds": by_group}


def cmd_check(a, tools: Toolbox) -> int:
    ok = True
    for name in TOOL_CANDIDATES:
        hit = tools.find(name, required=False)
        need = "optional" if name == "iqtree" else "required"
        print(f"{name:12s} {need:9s} {hit or 'NOT FOUND'}")
        ok &= bool(hit) or name == "iqtree"
    return 0 if ok else 1


def cmd_build_ref(a, tools: Toolbox) -> int:
    for marker in a.markers:
        recs = iter_pr2(a.pr2, marker, exclude_taxa=a.exclude)
        ref = build_refset(a.out / marker, marker, recs, tools, source=f"PR2: {a.pr2.name}",
                           **_thresholds(marker, a.thresholds), min_length=a.min_length,
                           threads=a.threads)
        print(f"{marker}: {ref.meta['n_sequences']} sequences, {ref.meta['n_backbone']} in backbone -> {ref.folder}")
    return 0


def cmd_build_rbcl_ncbi(a, tools: Toolbox) -> int:
    client = NcbiClient(email=a.email, api_key=a.api_key)
    recs = fetch_rbcl(client, query=a.query, max_records=a.max_records, min_length=a.min_length)
    a.out.mkdir(parents=True, exist_ok=True)
    raw = a.out / "rbcL_ncbi_lineages.fasta"
    write_lineage_fasta(raw, recs)
    ref = build_refset(a.out / "rbcL", "rbcL", recs, tools, source=f"NCBI nuccore: {a.query}",
                       **_thresholds("rbcL", a.thresholds), threads=a.threads)
    print(f"rbcL: {ref.meta['n_sequences']} sequences -> {ref.folder} (raw: {raw})")
    return 0


def cmd_build_ref_fasta(a, tools: Toolbox) -> int:
    recs = iter_lineage_fasta(a.fasta, exclude_taxa=a.exclude)
    ref = build_refset(a.out / a.marker, a.marker, recs, tools, source=f"FASTA: {a.fasta.name}",
                       **_thresholds(a.marker, a.thresholds), min_length=a.min_length,
                       threads=a.threads)
    print(f"{a.marker}: {ref.meta['n_sequences']} sequences -> {ref.folder}")
    return 0


def cmd_extract(a, tools: Toolbox) -> int:
    a.out.mkdir(parents=True, exist_ok=True)
    loci = []
    for b in find_bins(a.bins):
        loci.extend(extract_bin(b, tools, ExtractParams(threads=a.threads)))
    write_loci(loci, a.out / "loci.fasta", a.out / "loci.json")
    for l in loci:
        print(f"{l.locus_id}\t{l.contig}:{l.start}-{l.end}{l.strand}\t{l.length} bp\tcov={l.seed_coverage}\tintrons={len(l.introns)}")
    return 0


def cmd_run(a, tools: Toolbox) -> int:
    pp = PlaceParams(threads=a.threads, tree=a.tree, n_neighbours=a.neighbours, tie_consensus=a.tie_consensus,
                     check_mosaics=not a.no_mosaic_check)
    report = run_pipeline(a.bins, a.refs, a.out, tools, ExtractParams(threads=a.threads), pp)
    for b in report["bins"]:
        print(f"{b['bin']}\tnuclear: {b['nuclear_lineage'].split(';')[-1] if b['nuclear_lineage'] else '-'} "
              f"({b['nuclear_novelty'] or '-'})\tplastid: "
              f"{b['plastid_lineage'].split(';')[-1] if b['plastid_lineage'] else '-'} "
              f"({b['plastid_novelty'] or '-'})\tflags: {','.join(b['flags']) or '-'}")
    print(f"reports in {a.out}")
    return 0


def cmd_calibrate(a, tools: Toolbox) -> int:
    import json as _json

    from .calibrate import (CalibrateParams, calibrate, read_trials, run_trials, save_result,
                            select_queries, write_trials)
    from .refdb import RefSet

    ref = RefSet.load(a.refs / a.marker)
    a.out.mkdir(parents=True, exist_ok=True)
    trials_file = a.out / f"trials_{a.marker}.tsv"
    p = CalibrateParams(per_group=a.per_group, seed=a.seed, threads=a.threads, groups=a.groups)
    if a.reuse_trials and trials_file.exists():
        trials = read_trials(trials_file)
        n_queries = len({t.query for t in trials})
        print(f"{a.marker}: reusing {len(trials)} trials from {trials_file}")
    else:
        print(f"{a.marker}: choosing query species")
        queries = select_queries(ref, p)
        n_queries = len(queries)
        trials = run_trials(ref, queries, tools, a.out / f"work_{a.marker}", p)
        write_trials(trials_file, trials, ref)
    from .taxonomy import RULE_OF_THUMB_THRESHOLDS

    result = calibrate(trials, a.marker, RULE_OF_THUMB_THRESHOLDS[a.marker], n_queries, objective=a.objective,
                       keep=a.keep, current=(ref.thresholds, ref.group_thresholds))
    save_result(a.out, result, trials)
    cv = result.cross_validated
    print(_json.dumps({"thresholds": result.threshold_file_entry(),
                       "held_out_accuracy": {k: v["overall"] for k, v in cv.items()}},
                      indent=2))
    print(f"details in {a.out}; pass {a.out / 'thresholds.json'} to build-ref --thresholds to use them")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="algae_markers", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tool-dir", type=Path, help="folder holding blastn, mafft, FastTree, ...")
    sub = ap.add_subparsers(dest="cmd", required=True)

    sub.add_parser("check")

    p = sub.add_parser("build-ref", help="18S and plastid 16S references from PR2")
    p.add_argument("--pr2", type=Path, required=True, help="pr2_version_*_SSU_taxo_long.fasta(.gz)")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--markers", nargs="+", default=list(PR2_SELECT), choices=list(PR2_SELECT))
    p.add_argument("--exclude", nargs="*", default=[], help="drop references in these taxa (any rank)")
    p.add_argument("--min-length", type=int, default=1200)
    p.add_argument("--thresholds", type=Path, help="JSON with per-marker rank identity thresholds")
    p.add_argument("--threads", type=int, default=4)

    p = sub.add_parser("build-rbcl-ncbi", help="rbcL reference from NCBI GenBank")
    p.add_argument("--email", required=True, help="your e-mail, sent to NCBI as they require")
    p.add_argument("--api-key", help="NCBI API key (optional, faster)")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--query", default=DEFAULT_QUERY)
    p.add_argument("--max-records", type=int)
    p.add_argument("--min-length", type=int, default=500)
    p.add_argument("--thresholds", type=Path)
    p.add_argument("--threads", type=int, default=4)

    p = sub.add_parser("build-ref-fasta", help="reference from FASTA headers 'id lineage;...'")
    p.add_argument("--marker", required=True, choices=list(MARKERS))
    p.add_argument("--fasta", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--exclude", nargs="*", default=[])
    p.add_argument("--min-length", type=int, default=0)
    p.add_argument("--thresholds", type=Path)
    p.add_argument("--threads", type=int, default=4)

    p = sub.add_parser("extract", help="find marker genes only")
    p.add_argument("bins", nargs="+", type=Path, help="bin FASTA files or folders of them")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=4)

    p = sub.add_parser("run", help="extract, name, call novelty and place")
    p.add_argument("bins", nargs="+", type=Path, help="bin FASTA files or folders of them")
    p.add_argument("--refs", type=Path, required=True, help="folder holding 18S/, 16S_plastid/, rbcL/")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--tree", choices=["fasttree", "iqtree", "none"], default="fasttree")
    p.add_argument("--neighbours", type=int, default=15)
    p.add_argument("--tie-consensus", type=float, default=PlaceParams.tie_consensus,
                   help="share of the near-best BLAST hits that must agree on a name (1.0 = strict LCA)")

    p.add_argument("--no-mosaic-check", action="store_true",
                   help="skip the chimera and short-reference check on loci that look new")

    p = sub.add_parser("calibrate", help="measure novelty thresholds by leave-one-taxon-out tests")
    p.add_argument("--refs", type=Path, required=True, help="folder holding 18S/, 16S_plastid/, rbcL/")
    p.add_argument("--marker", required=True, choices=list(MARKERS))
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--per-group", type=int, default=300, help="query species per algal lineage")
    p.add_argument("--groups", nargs="*", help="only these algal lineages (default: all)")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--reuse-trials", action="store_true", help="refit from an earlier trials_<marker>.tsv")
    p.add_argument("--objective", choices=["conservative", "balanced"], default="conservative",
                   help="conservative: claim novelty at a rank only below the identity of --keep of real "
                        "same-rank pairs; balanced: weigh false and missed novelty equally")
    p.add_argument("--keep", type=float, default=0.9, help="for --objective conservative (default 0.9)")

    a = ap.parse_args(argv)
    tools = Toolbox(a.tool_dir)
    handlers = {
        "check": cmd_check,
        "build-ref": cmd_build_ref,
        "build-rbcl-ncbi": cmd_build_rbcl_ncbi,
        "build-ref-fasta": cmd_build_ref_fasta,
        "extract": cmd_extract,
        "run": cmd_run,
        "calibrate": cmd_calibrate,
    }
    try:
        return handlers[a.cmd](a, tools)
    except ToolError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
