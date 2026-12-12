"""Command line: python -m algae_markers <command> ...

  check            report which external tools are found
  build-ref        build 18S and plastid 16S references from a PR2 FASTA
  build-rbcl-ncbi  build the rbcL reference from NCBI GenBank
  build-ref-fasta  build any marker reference from a FASTA with lineages
  extract          find marker genes in bins (no references needed)
  run              extract, name, call novelty and place on trees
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
from .taxonomy import DEFAULT_THRESHOLDS, Thresholds
from .tools import TOOL_CANDIDATES, Toolbox, ToolError


def _thresholds(marker: str, path: Path | None) -> Thresholds:
    if path is None:
        return DEFAULT_THRESHOLDS[marker]
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    return Thresholds.from_dict(data.get(marker, data))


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
                           thresholds=_thresholds(marker, a.thresholds), min_length=a.min_length,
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
                       thresholds=_thresholds("rbcL", a.thresholds), threads=a.threads)
    print(f"rbcL: {ref.meta['n_sequences']} sequences -> {ref.folder} (raw: {raw})")
    return 0


def cmd_build_ref_fasta(a, tools: Toolbox) -> int:
    recs = iter_lineage_fasta(a.fasta, exclude_taxa=a.exclude)
    ref = build_refset(a.out / a.marker, a.marker, recs, tools, source=f"FASTA: {a.fasta.name}",
                       thresholds=_thresholds(a.marker, a.thresholds), min_length=a.min_length,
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
    pp = PlaceParams(threads=a.threads, tree=a.tree, n_neighbours=a.neighbours)
    report = run_pipeline(a.bins, a.refs, a.out, tools, ExtractParams(threads=a.threads), pp)
    for b in report["bins"]:
        print(f"{b['bin']}\tnuclear: {b['nuclear_lineage'].split(';')[-1] if b['nuclear_lineage'] else '-'} "
              f"({b['nuclear_novelty'] or '-'})\tplastid: "
              f"{b['plastid_lineage'].split(';')[-1] if b['plastid_lineage'] else '-'} "
              f"({b['plastid_novelty'] or '-'})\tflags: {','.join(b['flags']) or '-'}")
    print(f"reports in {a.out}")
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

    a = ap.parse_args(argv)
    tools = Toolbox(a.tool_dir)
    handlers = {
        "check": cmd_check,
        "build-ref": cmd_build_ref,
        "build-rbcl-ncbi": cmd_build_rbcl_ncbi,
        "build-ref-fasta": cmd_build_ref_fasta,
        "extract": cmd_extract,
        "run": cmd_run,
    }
    try:
        return handlers[a.cmd](a, tools)
    except ToolError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
