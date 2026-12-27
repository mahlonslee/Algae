"""Command line: `euk-qc run ...`, `euk-qc scan-markers ...`, `euk-qc scan-rrna ...`,
`euk-qc link-rrna ...`, `euk-qc commands ...` and `euk-qc build-db ...`.

Run `python -m euk_qc run --help` for the options. Works the same on Windows
(PowerShell or cmd) and Linux; paths may use either separator.
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import sys
from pathlib import Path

from . import __version__, refdb
from .core import NUCLEAR_KEEP, evaluate_bin
from .params import Params
from .readers import (read_busco_table, read_depth_table, read_eukcc, read_fasta, read_generic_markers,
                      read_host_screen, read_id_list, read_rrna, read_tiara, write_fasta)
from .taxonomy import Taxonomy
from .votes import DEFAULT_COLUMNS, build_votes, read_diamond, read_organelle_subjects

FASTA_SUFFIXES = (".fa", ".fna", ".fasta", ".fas", ".fsa", ".fa.gz", ".fna.gz", ".fasta.gz", ".fas.gz", ".fsa.gz")

SUMMARY_COLUMNS = [
    "bin", "tier", "alga_call", "lineage", "completeness", "duplication",
    "duplication_effective", "duplication_haplotig_like", "duplication_cross_taxon",
    "fragmented_pct", "strict_score", "markers_total", "completeness_before", "duplication_before",
    "chimera", "host_veto", "input_bp", "nuclear_bp", "nuclear_contigs", "eukaryote_fraction",
    "nuclear_depth", "removed_prokaryote_bp", "removed_host_bp", "removed_host_kmer_bp",
    "removed_foreign_eukaryote_bp",
    "plastid_bp", "plastid_circular", "mitochondrion_bp", "mitochondrion_circular",
    "nuclear_rrna", "nuclear_rrna_linked", "flags", "reasons",
    "duplication_identical_copies",     # last, so readers that count columns keep working
    "marker_set",                       # the BUSCO set the bin was graded on (added after the above)
    # prokaryote screen (added after the above): domain kinds of all DIAMOND loci, and Tiara
    "eukaryote_locus_share", "prokaryote_locus_share", "mixed_locus_share", "tiara_prokaryote_fraction",
    # relative completeness (added after the above): completeness on the bin's lineage kept list,
    # the list, its number of reference genomes, and whether the tier was set on it or on raw
    "relative_completeness", "relative_list", "relative_refs", "tier_basis",
    # ploidy check (added after the above): duplicated markers labelled possible ploidy (label only)
    "duplication_ploidy_like",
    # field standards (added after the above): the duplication the tier used and its basis, the
    # rRNA types an HQ-by-markers bin lacks and the rule, and scores reported for comparison
    "duplication_tier", "tier_duplication_basis", "hq_markers", "missing_rrna", "hq_rrna_rule",
    "reference_completeness", "reference_duplication", "reference_markers_total",
    "eukcc_completeness", "eukcc_contamination", "eukcc_lineage",
]


def _bin_name(path: Path) -> str:
    name = path.name
    for suf in sorted(FASTA_SUFFIXES, key=len, reverse=True):
        if name.lower().endswith(suf):
            return name[: -len(suf)]
    return path.stem


def find_bins(paths) -> list[Path]:
    out = []
    for p in map(Path, paths):
        if p.is_dir():
            out.extend(sorted(q for q in p.iterdir()
                              if q.is_file() and q.name.lower().endswith(FASTA_SUFFIXES)))
        elif p.exists():
            out.append(p)
        elif any(ch in str(p) for ch in "*?["):
            # PowerShell and cmd do not expand wildcards, so do it here
            found = sorted(q for q in p.parent.glob(p.name)
                           if q.is_file() and q.name.lower().endswith(FASTA_SUFFIXES))
            if not found:
                raise SystemExit(f"no bin FASTA files match {p}")
            out.extend(found)
        else:
            raise SystemExit(f"bin file not found: {p}")
    return out


def find_marker_table(markers: Path, name: str) -> Path | None:
    if markers.is_file():
        return markers
    for cand in (markers / f"{name}.full_table.tsv", markers / f"{name}.tsv",
                 markers / name / "full_table.tsv", markers / name / "full_table_busco_format.tsv"):
        if cand.is_file():
            return cand
    hits = sorted((markers / name).glob("**/full_table.tsv")) if (markers / name).is_dir() else []
    return hits[0] if hits else None


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="euk-qc", description=__doc__)
    ap.add_argument("--version", action="version", version=f"euk-qc {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("run", help="check one or more eukaryotic bins")
    r.add_argument("--bins", nargs="+", required=True, help="bin FASTA files or folders of them")
    r.add_argument("--out", required=True, help="output folder")
    r.add_argument("--tiara", nargs="*", default=[], help="Tiara out.txt file(s)")
    r.add_argument("--diamond", nargs="*", default=[], help="DIAMOND tabular output(s)")
    r.add_argument("--diamond-columns", default=" ".join(DEFAULT_COLUMNS),
                   help="the --outfmt 6 field list the DIAMOND files were written with")
    r.add_argument("--taxdump", help="folder holding NCBI nodes.dmp and names.dmp")
    r.add_argument("--lineages", help="TSV: taxid or subject id <tab> d__...;p__...;c__... lineage")
    r.add_argument("--organelle-subjects", help="TSV: subject id <tab> plastid|mitochondrion")
    r.add_argument("--markers", help="BUSCO/compleasm full_table.tsv, a folder of them per bin, or a generic hit table")
    r.add_argument("--markers-format", choices=["busco", "generic"], default="busco")
    r.add_argument("--marker-list", help="all marker ids of the set (needed with --markers-format generic)")
    r.add_argument("--marker-subset", help="grade with only these marker ids (the hold-out half)")
    r.add_argument("--rrna", nargs="*", default=[],
                   help="barrnap GFF3, scan-rrna's rrna.tsv, or a contig<tab>type TSV")
    r.add_argument("--reference-markers",
                   help="a second marker table (same forms as --markers), normally eukaryota_odb12, scored "
                        "after cleaning and reported beside the grade for comparison with other catalogues; "
                        "it does not set the tier")
    r.add_argument("--reference-markers-format", choices=["busco", "generic"], default="busco")
    r.add_argument("--eukcc", nargs="*", default=[],
                   help="EukCC 2 eukcc.tsv (and bad_quality.tsv), reported beside the grade; EukCC needs "
                        "over ~16 GB RAM, and `eukcc folder --no_merge` to score bins as they are")
    r.add_argument("--rrna-links", nargs="*", default=[],
                   help="link-rrna's rrna_links.tsv: rRNA arrays outside the bins, tied to a bin "
                        "through the assembly graph")
    r.add_argument("--depth", nargs="*", default=[], help="contig<tab>depth TSV(s); else read from headers")
    r.add_argument("--circular", nargs="*", default=[], help="file(s) listing circular contig ids")
    r.add_argument("--config", help="JSON file overriding parameters (see params.py)")
    r.add_argument("--host-screen", nargs="*", default=[],
                   help="host_filter screen TSV(s): contigs matching a host reference genome are host")
    r.add_argument("--host-kmer-min-containment", type=float,
                   help="share of a contig's sampled k-mers in one host genome to call it host (default 0.3)")
    r.add_argument("--host-kmer-min-hits", type=int, help="and at least this many k-mers (default 3)")
    r.add_argument("--host-clades", nargs="*", help="override host clades (default Metazoa Embryophyta Fungi)")
    r.add_argument("--no-ploidy-aware", action="store_true", help="count haplotig-like duplicates as contamination")
    r.add_argument("--purge-foreign", action="store_true", help="move other-phylum eukaryote contigs out of failing bins")
    r.add_argument("--no-fasta", action="store_true", help="do not write cleaned FASTA files")

    o = sub.add_parser("organelles", help="type the small bins and circles left outside the nuclear "
                                          "bins as plastid or mitochondrion, and pair them with a nuclear bin")
    o.add_argument("--seqs", nargs="+", required=True,
                   help="FASTA files or folders of them: the solver's circles and its bins too small "
                        "for `run` (one file per bin)")
    o.add_argument("--out", required=True, help="output folder")
    o.add_argument("--bins-summary", help="summary.tsv of `run` on the same sample's nuclear bins "
                                          "(their lineage, tier and depth are used for pairing)")
    o.add_argument("--circular-glob", default="",
                   help="file names matching this pattern are closed circles (e.g. 'ns1circ*')")
    o.add_argument("--tiara", nargs="*", default=[], help="Tiara out.txt file(s)")
    o.add_argument("--diamond", nargs="*", default=[], help="DIAMOND tabular output(s)")
    o.add_argument("--diamond-columns", default=" ".join(DEFAULT_COLUMNS))
    o.add_argument("--taxdump", help="folder holding NCBI nodes.dmp and names.dmp")
    o.add_argument("--lineages", help="TSV: taxid or subject id <tab> lineage")
    o.add_argument("--organelle-subjects", help="TSV: subject id <tab> plastid|mitochondrion")
    o.add_argument("--depth", nargs="*", default=[], help="contig<tab>depth TSV(s); else read from headers")
    o.add_argument("--circular", nargs="*", default=[], help="file(s) listing circular contig ids")
    o.add_argument("--config", help="JSON file overriding parameters (see params.py)")
    o.add_argument("--host-screen", nargs="*", default=[], help="host_filter screen TSV(s)")
    o.add_argument("--host-kmer-min-containment", type=float)
    o.add_argument("--host-kmer-min-hits", type=int)
    o.add_argument("--host-clades", nargs="*")
    o.add_argument("--no-fasta", action="store_true", help="do not write organelle FASTA files")

    s = sub.add_parser("organelle-subjects",
                       help="write the --organelle-subjects TSV from organelle protein FASTA files "
                            "(for example RefSeq plastid.*.protein.faa.gz and mitochondrion.*.protein.faa.gz; "
                            "the same proteins must be in the DIAMOND database)")
    s.add_argument("--plastid", nargs="*", default=[], help="plastid-encoded protein FASTA(s)")
    s.add_argument("--mitochondrion", nargs="*", default=[], help="mitochondrion-encoded protein FASTA(s)")
    s.add_argument("--out", required=True, help="TSV to write")

    from .scan import add_parser as add_scan_parser
    add_scan_parser(sub)

    q = sub.add_parser("scan-rrna", help="find nuclear 18S, 5.8S and 28S rRNA genes (and decoy "
                                         "16S/23S) with blastn; works on Windows, unlike barrnap")
    q.add_argument("--bins", nargs="+", required=True, help="FASTA files or folders of them")
    q.add_argument("--out", required=True, help="output folder (rrna.tsv, rrna.gff3, rrna_hits.tsv)")
    q.add_argument("--threads", type=int, default=1)
    q.add_argument("--tool-dir", help="folder holding blastn and makeblastdb (else PATH, "
                                      "EUK_QC_TOOL_DIR or ALGAE_MARKERS_TOOL_DIR)")
    q.add_argument("--scratch", help="temp folder without spaces in its path (else EUK_QC_SCRATCH or the system temp)")
    q.add_argument("--seeds", help="seed panel FASTA(.gz) (default: the shipped data/rrna_seeds.fasta.gz)")
    q.add_argument("--min-seed-coverage", type=float, help="share of the best seed a locus must cover (default 0.25)")
    q.add_argument("--task", choices=["blastn", "dc-megablast"], help="blastn task (default blastn)")
    q.add_argument("--hits", help=argparse.SUPPRESS)  # re-call a finished search (tests)

    k = sub.add_parser("link-rrna", help="find rRNA arrays the binner left out (in the assembly "
                                         "graph) and tie them to a bin through graph and read-pair links")
    k.add_argument("--graph", required=True, help="bm-graph output folder (unitig_graph.gfa, "
                                                  "unitig_links.tsv, unitig_prof.tsv)")
    k.add_argument("--paths", nargs="+", required=True,
                   help="the solver's contigs.paths.tsv (kept bins); the unitigs listed are 'binned'")
    k.add_argument("--bins", help="the solver's kept_bins folder (names the bin of each contig; "
                                  "else the contig name up to '_c')")
    k.add_argument("--out", required=True, help="output folder (rrna_links.tsv, unbinned_scan/)")
    k.add_argument("--threads", type=int, default=1)
    k.add_argument("--tool-dir")
    k.add_argument("--scratch")
    k.add_argument("--max-hops", type=int, help="GFA edges from an rRNA unitig a spacer may be (default 3)")
    k.add_argument("--min-share", type=float, help="share of the contact weight one bin needs (default 0.7)")
    k.add_argument("--min-weight", type=float, help="contact weight the bin needs (default 3)")
    k.add_argument("--hits", help=argparse.SUPPRESS)

    c = sub.add_parser("commands", help="print the tool commands that make this check's inputs")
    c.add_argument("--bin", default="bin.fa")
    c.add_argument("--diamond-db", default="algae_ref.dmnd")
    c.add_argument("--lineage", default="chlorophyta_odb12")
    c.add_argument("--threads", type=int, default=16)

    refdb.add_parser(sub)
    return ap


def cmd_commands(args) -> int:
    cols = " ".join(DEFAULT_COLUMNS)
    b = args.bin
    print(f"""# 1. Contig domain and organelle labels (Tiara needs Python 3.8 or 3.9; use its own env)
tiara -i {b} -o {b}.tiara.txt -m 1000 -t {args.threads} --probabilities

# 2. Protein taxon votes (DIAMOND has native Windows and Linux builds)
diamond blastx -q {b} -d {args.diamond_db} -o {b}.diamond.tsv --threads {args.threads} \\
    --range-culling -F 15 --top 10 --evalue 1e-5 --outfmt 6 {cols}

# 3. Marker completeness, any one of:
#    Linux:   compleasm run -a {b} -o {b}.compleasm -l {args.lineage} -t {args.threads}
#    Linux:   busco -i {b} -m genome -l {args.lineage} -o {b}.busco -c {args.threads}
#    Windows: python -m euk_qc scan-markers --bins {b} --lineage <busco>/{args.lineage} --out markers \\
#                 --threads {args.threads}     (the bm-scg-m4 scanner; then pass --markers markers)

# 4. Nuclear 18S/28S for the HQ tier, either of:
#    Windows or Linux: python -m euk_qc scan-rrna --bins {b} --out rrna --threads {args.threads}
#                      (blastn; then pass --rrna rrna/rrna.tsv)
#    Linux:            barrnap --kingdom euk --threads {args.threads} {b} > {b}.rrna.gff
#    rDNA arrays the binner left out: python -m euk_qc link-rrna --graph <assembly> \
#        --paths <solver>/contigs.paths.tsv --bins <solver>/kept_bins --out rrna_links
#        (then pass --rrna-links rrna_links/rrna_links.tsv)

# 5. The check
python -m euk_qc run --bins {b} --out qc_out --tiara {b}.tiara.txt --diamond {b}.diamond.tsv \\
    --taxdump taxdump/ --markers {b}.compleasm/{args.lineage}/full_table.tsv --rrna {b}.rrna.gff
""")
    return 0


def _merge(readers, files):
    out = {}
    for f in files:
        out.update(readers(f))
    return out


def _merge_rrna(files) -> dict[str, set[str]]:
    """contig -> rRNA types over all files: a contig named in two of them keeps both's types."""
    out: dict[str, set[str]] = {}
    for f in files:
        for contig, types in read_rrna(f).items():
            out.setdefault(contig, set()).update(types)
    return out


def _merge_host_screens(files, params: Params) -> dict:
    """One hit per contig over all screens (one per host genome, say), ranked as host_filter ranks
    several sketches: a hit that meets both host thresholds first, then containment, then k-mers."""
    def rank(h):
        return (h.hits >= params.host_kmer_min_hits and h.containment >= params.host_kmer_min_containment,
                h.containment, h.hits)
    out: dict = {}
    for f in files:
        for contig, hit in read_host_screen(f).items():
            if contig not in out or rank(hit) > rank(out[contig]):
                out[contig] = hit
    return out


def _read_tiara_files(files) -> dict:
    """Tiara needs its own old Python environment, so its file can be absent when that
    environment is broken. Name the option in the error instead of a traceback."""
    try:
        return _merge(read_tiara, files)
    except OSError as exc:
        raise ValueError(f"{exc}; leave --tiara out to run without Tiara") from exc


def _warn_unused_tiara(files, tiara, contig_ids) -> None:
    if files and not any(c in tiara for c in contig_ids):
        print("warning: --tiara names none of these contigs (empty file, failed run, or another "
              "assembly?); running as if without Tiara", file=sys.stderr)


def cmd_run(args) -> int:
    params = Params.from_json(args.config) if args.config else Params()
    if args.host_clades is not None:
        params.host_clades = list(args.host_clades)
    if args.host_kmer_min_containment is not None:
        params.host_kmer_min_containment = args.host_kmer_min_containment
    if args.host_kmer_min_hits is not None:
        params.host_kmer_min_hits = args.host_kmer_min_hits
    if args.no_ploidy_aware:
        params.ploidy_aware = False
    if args.purge_foreign:
        params.purge_foreign_eukaryotes = True

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    bins = find_bins(args.bins)
    if not bins:
        print("no bin FASTA files found", file=sys.stderr)
        return 2

    try:
        tiara = _read_tiara_files(args.tiara)
    except ValueError as exc:
        print(f"--tiara: {exc}", file=sys.stderr)
        return 2
    depths = _merge(read_depth_table, args.depth)
    # a folder stands for the table scan-rrna / link-rrna wrote in it (the runner passes {out})
    rrna_files = [Path(f) / "rrna.tsv" if Path(f).is_dir() else f for f in args.rrna]
    rrna = _merge_rrna(rrna_files)
    rrna_links: dict = {}
    if args.rrna_links:
        from .link import read_links
        for f in (Path(f) / "rrna_links.tsv" if Path(f).is_dir() else f for f in args.rrna_links):
            for b, rows in read_links(f).items():
                rrna_links.setdefault(b, []).extend(rows)
    try:
        eukcc = {}
        for f in args.eukcc:            # eukcc.tsv first, so a bad_quality.tsv row does not replace it
            for k, v in read_eukcc(f).items():
                if k not in eukcc or not v["bad_quality"]:
                    eukcc[k] = v
    except (ValueError, OSError) as exc:
        print(f"--eukcc: {exc}", file=sys.stderr)
        return 2
    try:
        host_screen = _merge_host_screens(args.host_screen, params)
    except (ValueError, OSError) as exc:
        print(f"--host-screen: {exc}", file=sys.stderr)
        return 2
    circular = set()
    for f in args.circular:
        circular |= read_id_list(f)
    organelle_subjects = read_organelle_subjects(args.organelle_subjects) if args.organelle_subjects else {}
    marker_list = read_id_list(args.marker_list) if args.marker_list else None
    subset = read_id_list(args.marker_subset) if args.marker_subset else None

    taxonomy = None
    if args.diamond:
        if args.taxdump:
            td = Path(args.taxdump)
            taxonomy = Taxonomy.from_ncbi_taxdump(td / "nodes.dmp", td / "names.dmp")
        elif args.lineages:
            taxonomy = Taxonomy.from_lineage_tsv(args.lineages)
        else:
            print("--diamond needs --taxdump or --lineages", file=sys.stderr)
            return 2

    bin_contigs = {path: list(read_fasta(path)) for path in bins}
    names = [_bin_name(p) for p in bin_contigs]
    dup_names = sorted({n for n in names if names.count(n) > 1})
    if dup_names:
        print(f"bin names occur more than once: {', '.join(dup_names)}; give each bin a unique "
              "file name (for example prefix the sample)", file=sys.stderr)
        return 2
    _warn_unused_tiara(args.tiara, tiara, (c.id for cs in bin_contigs.values() for c in cs))
    seen: dict[str, Path] = {}
    for path, cs in bin_contigs.items():
        for c in cs:
            if c.id in seen and seen[c.id] != path:
                print(f"contig id {c.id} occurs in both {seen[c.id]} and {path}; Tiara, depth and "
                      "DIAMOND inputs are keyed by contig id, so run bins from different assemblies "
                      "separately or rename contigs to be unique", file=sys.stderr)
                return 2
            seen[c.id] = path
    all_ids = set(seen)
    votes = {}
    if args.diamond:
        raw = {}
        cols = args.diamond_columns.split()
        for f in args.diamond:
            for contig, queries in read_diamond(f, all_ids, cols).items():
                for q, hits in queries.items():
                    raw.setdefault(contig, {}).setdefault(q, []).extend(hits)
        votes = build_votes(raw, taxonomy, params, organelle_subjects)

    if args.markers and Path(args.markers).is_file() and len(bin_contigs) > 1:
        print("warning: --markers is a single file but several bins were given; the same table "
              "is used for every bin", file=sys.stderr)
    rows = []
    for path, contigs in bin_contigs.items():
        name = _bin_name(path)
        table = None
        if args.markers:
            mpath = find_marker_table(Path(args.markers), name)
            if mpath is None:
                print(f"warning: no marker table found for bin {name}; completeness not scored",
                      file=sys.stderr)
            else:
                table = (read_busco_table(mpath) if args.markers_format == "busco"
                         else read_generic_markers(mpath, marker_list))
        ref_table = None
        if args.reference_markers:
            rpath = find_marker_table(Path(args.reference_markers), name)
            if rpath is None:
                print(f"warning: no reference marker table found for bin {name}", file=sys.stderr)
            else:
                ref_table = (read_busco_table(rpath) if args.reference_markers_format == "busco"
                             else read_generic_markers(rpath, marker_list))
        if args.eukcc and name not in eukcc:
            print(f"warning: no EukCC row for bin {name}", file=sys.stderr)
        result = evaluate_bin(name, contigs, tiara=tiara, votes=votes, depths=depths,
                              circular_ids=circular, markers=table, marker_subset=subset,
                              rrna=rrna, rrna_linked=rrna_links.get(name), host_screen=host_screen,
                              params=params, reference_markers=ref_table, eukcc=eukcc.get(name))
        write_bin_outputs(out, result, not args.no_fasta)
        rows.append(result.summary)
        s = result.summary
        print(f"{name}\t{s['tier']}\t{s['alga_call']}\t"
              f"C={s['markers'].get('completeness', 'NA')}\tD={s['markers'].get('duplication_tier', 'NA')}")

    write_summary(out / "summary.tsv", rows)
    run_info = {"version": __version__, "params": params.to_dict(), "argv": sys.argv[1:]}
    (out / "params.json").write_text(json.dumps(run_info, indent=2), encoding="utf-8")
    return 0


def write_bin_outputs(out: Path, result, fasta: bool) -> None:
    name = result.name
    (out / f"{name}.qc.json").write_text(json.dumps(result.summary, indent=2, default=list), encoding="utf-8")
    with open(out / f"{name}.contigs.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("contig\tlength\tdepth\tcircular\tcategory\treason\ttiara\tdiamond_loci\tlineage\thost_kmers\n")
        for k in result.calls:
            t = f"{k.tiara.first}/{k.tiara.second}" if k.tiara else ""
            loci = k.vote.n_loci if k.vote else 0
            lin = k.vote.lineage.as_string() if k.vote else ""
            depth = "" if k.depth is None else f"{k.depth:g}"
            hk = f"{k.host_kmer.host}:{k.host_kmer.hits}/{k.host_kmer.sampled}" if k.host_kmer else ""
            fh.write(f"{k.contig.id}\t{k.contig.length}\t{depth}\t{int(k.contig.circular)}\t"
                     f"{k.category}\t{k.reason}\t{t}\t{loci}\t{lin}\t{hk}\n")
    groups = {"nuclear": NUCLEAR_KEEP, "plastid": ("plastid",), "mitochondrion": ("mitochondrion",),
              "removed": ("prokaryote", "host", "foreign_eukaryote", "short")}
    for label, cats in groups.items():
        # a rerun into the same folder must not leave a FASTA from the last run behind
        target = out / f"{name}.{label}.fa"
        target.unlink(missing_ok=True)
        contigs = result.contigs(*cats)
        if fasta and contigs:
            write_fasta(target, contigs)


def write_summary(path: Path, rows) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(SUMMARY_COLUMNS) + "\n")
        for s in rows:
            m, mb = s["markers"], s["markers_before_cleaning"]
            ref, ek = s.get("reference_markers") or {}, s.get("eukcc") or {}
            vals = {
                **{k: s.get(k) for k in SUMMARY_COLUMNS},
                **{k: m.get(k) for k in ("completeness", "duplication", "duplication_effective",
                                         "duplication_haplotig_like", "duplication_cross_taxon",
                                         "duplication_identical_copies", "duplication_ploidy_like",
                                         "duplication_tier", "fragmented_pct", "strict_score",
                                         "markers_total")},
                "missing_rrna": ",".join(s.get("missing_rrna", [])),
                "reference_completeness": ref.get("completeness"),
                "reference_duplication": ref.get("duplication"),
                "reference_markers_total": ref.get("markers_total"),
                "eukcc_completeness": ek.get("completeness"),
                "eukcc_contamination": ek.get("contamination"),
                "eukcc_lineage": ek.get("lineage"),
                "completeness_before": mb.get("completeness"),
                "duplication_before": mb.get("duplication"),
                "chimera": s["chimera"]["status"],
                "nuclear_rrna": ",".join(s["nuclear_rrna"]),
                "nuclear_rrna_linked": ",".join(s.get("nuclear_rrna_linked", [])),
                "flags": " | ".join(s["flags"]),
                "reasons": " | ".join(s["reasons"]),
            }
            fh.write("\t".join("" if vals[k] is None else str(vals[k]) for k in SUMMARY_COLUMNS) + "\n")


def _params(args) -> Params:
    params = Params.from_json(args.config) if args.config else Params()
    if args.host_clades is not None:
        params.host_clades = list(args.host_clades)
    if args.host_kmer_min_containment is not None:
        params.host_kmer_min_containment = args.host_kmer_min_containment
    if args.host_kmer_min_hits is not None:
        params.host_kmer_min_hits = args.host_kmer_min_hits
    return params


def cmd_organelles(args) -> int:
    from .organelles import evaluate_sample, read_bin_summary, write_outputs
    params = _params(args)
    out = Path(args.out)
    paths = find_bins(args.seqs)
    files: dict = {}
    seen: dict[str, str] = {}
    for p in paths:
        name = _bin_name(p)
        if name in files:
            print(f"file name {name} occurs more than once", file=sys.stderr)
            return 2
        files[name] = list(read_fasta(p))
        glob_hit = args.circular_glob and (fnmatch.fnmatch(p.name, args.circular_glob)
                                           or fnmatch.fnmatch(name, args.circular_glob))
        for c in files[name]:
            if glob_hit:
                c.circular = True
            if c.id in seen:
                print(f"contig id {c.id} occurs in both {seen[c.id]} and {name}", file=sys.stderr)
                return 2
            seen[c.id] = name
    bins = []
    if args.bins_summary:
        if Path(args.bins_summary).is_file():
            bins = read_bin_summary(args.bins_summary)
        else:
            print(f"warning: {args.bins_summary} not found; nothing to pair with", file=sys.stderr)
    try:
        tiara = _read_tiara_files(args.tiara)
    except ValueError as exc:
        print(f"--tiara: {exc}", file=sys.stderr)
        return 2
    _warn_unused_tiara(args.tiara, tiara, seen)
    depths = _merge(read_depth_table, args.depth)
    try:
        host_screen = _merge_host_screens(args.host_screen, params)
    except (ValueError, OSError) as exc:
        print(f"--host-screen: {exc}", file=sys.stderr)
        return 2
    circular = set()
    for f in args.circular:
        circular |= read_id_list(f)
    votes = {}
    if args.diamond:
        if args.taxdump:
            td = Path(args.taxdump)
            taxonomy = Taxonomy.from_ncbi_taxdump(td / "nodes.dmp", td / "names.dmp")
        elif args.lineages:
            taxonomy = Taxonomy.from_lineage_tsv(args.lineages)
        else:
            print("--diamond needs --taxdump or --lineages", file=sys.stderr)
            return 2
        subjects = read_organelle_subjects(args.organelle_subjects) if args.organelle_subjects else {}
        raw = {}
        for f in args.diamond:
            for contig, queries in read_diamond(f, set(seen), args.diamond_columns.split()).items():
                for q, hits in queries.items():
                    raw.setdefault(contig, {}).setdefault(q, []).extend(hits)
        votes = build_votes(raw, taxonomy, params, subjects)
    result = evaluate_sample(files, bins, tiara=tiara, votes=votes, depths=depths, host_screen=host_screen,
                             circular_ids=circular, circular_glob=args.circular_glob, params=params)
    write_outputs(out, result, bins, not args.no_fasta, write_fasta)
    run_info = {"version": __version__, "params": params.to_dict(), "argv": sys.argv[1:]}
    (out / "params.json").write_text(json.dumps(run_info, indent=2), encoding="utf-8")
    for f in result:
        print(f"{f.name}\t{f.category}\t{f.bp}\t{f.paired_bin or '-'}\t{f.pair_basis}")
    return 0


def cmd_organelle_subjects(args) -> int:
    n = 0
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        for kind, paths in (("plastid", args.plastid), ("mitochondrion", args.mitochondrion)):
            for p in paths:
                for c in read_fasta(p):
                    fh.write(f"{c.id}\t{kind}\n")
                    n += 1
    if not n:
        print("no proteins read; give --plastid and/or --mitochondrion FASTA files", file=sys.stderr)
        return 2
    print(f"{n} organelle-encoded proteins written to {args.out}")
    return 0


def cmd_scan_rrna(args) -> int:
    from . import rrna as rr
    p = rr.ScanParams()
    if args.min_seed_coverage is not None:
        p.min_seed_coverage = args.min_seed_coverage
    if args.task:
        p.task = args.task
    files = find_bins(args.bins)
    if not files:
        print("no FASTA files found", file=sys.stderr)
        return 2
    try:
        loci = rr.scan(files, Path(args.out), threads=args.threads, params=p, tool_dir=args.tool_dir,
                       scratch=args.scratch, seeds=Path(args.seeds) if args.seeds else None,
                       hits_tsv=Path(args.hits) if args.hits else None)
    except rr.RrnaError as exc:
        print(f"scan-rrna: {exc}", file=sys.stderr)
        return 1
    (Path(args.out) / "params.json").write_text(json.dumps(
        {"version": __version__, "params": p.to_dict(), "argv": sys.argv[1:]}, indent=2), encoding="utf-8")
    counted = [l for l in loci if l.counted]
    by_type: dict[str, int] = {}
    for l in counted:
        by_type[l.type] = by_type.get(l.type, 0) + 1
    print(f"{len(files)} file(s): {len(counted)} nuclear rRNA loci counted "
          f"({', '.join(f'{v} {k}' for k, v in sorted(by_type.items())) or 'none'}) -> {args.out}")
    return 0


def cmd_link_rrna(args) -> int:
    from . import link as lk
    from . import rrna as rr
    p = lk.LinkParams()
    for a in ("max_hops", "min_share", "min_weight"):
        if getattr(args, a) is not None:
            setattr(p, a, getattr(args, a))
    gfa = Path(args.graph) / "unitig_graph.gfa"
    if not gfa.is_file():
        print(f"link-rrna: no {gfa}", file=sys.stderr)
        return 2
    try:
        rows = lk.link(Path(args.graph), args.paths, Path(args.out),
                       bins_dir=Path(args.bins) if args.bins else None, threads=args.threads, params=p,
                       tool_dir=args.tool_dir, scratch=args.scratch,
                       hits_tsv=Path(args.hits) if args.hits else None)
    except rr.RrnaError as exc:
        print(f"link-rrna: {exc}", file=sys.stderr)
        return 1
    (Path(args.out) / "params.json").write_text(json.dumps(
        {"version": __version__, "params": p.to_dict(), "argv": sys.argv[1:]}, indent=2), encoding="utf-8")
    for r in rows:
        print(f"{r['component']}\t{r['rrna_types']}\t{r['status']}\t{r['bin'] or '-'}\t"
              f"weight={r['contact_weight']}\tshare={r['share']}")
    print(f"{len(rows)} rDNA component(s) outside the bins; "
          f"{sum(1 for r in rows if r['status'] == 'linked')} linked -> {args.out}")
    return 0


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if args.cmd == "scan-rrna":
        return cmd_scan_rrna(args)
    if args.cmd == "link-rrna":
        return cmd_link_rrna(args)
    if args.cmd == "commands":
        return cmd_commands(args)
    if args.cmd == "organelles":
        return cmd_organelles(args)
    if args.cmd == "organelle-subjects":
        return cmd_organelle_subjects(args)
    if args.cmd == "build-db":
        return refdb.cmd_build_db(args)
    if args.cmd == "scan-markers":
        from .scan import cmd_scan_markers
        return cmd_scan_markers(args)
    return cmd_run(args)


if __name__ == "__main__":
    sys.exit(main())
