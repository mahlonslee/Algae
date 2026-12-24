"""Build the submission package: choose the MAGs, check them, and write what NCBI and ENA ask for.

Nothing is sent anywhere. The output folder holds tables and FASTA files that a person reviews
and then uploads (NCBI Submission Portal, ENA Webin or genome_uploader).
"""

from __future__ import annotations

import hashlib
import re
import time
from dataclasses import dataclass, field
from pathlib import Path

from . import derep as derep_mod
from . import fasta as fa
from .config import Config
from .metadata import (HABITAT_DEFAULTS, deg, ena_date, ena_metagenomes, is_missing, metagenome_for, ncbi_latlon,
                       parse_latlon, split_geo, valid_date)
from .naming import propose
from .pilot import Pilot, bin_files, job_for, qc_tier
from .tables import read_tsv, write_text, write_tsv

PASS, WARN, FAIL = "PASS", "WARN", "FAIL"
BOTH, NCBI, ENA = "both", "ncbi", "ena"

HQ_TEXT = ("Multiple fragments where gaps span repetitive regions. Presence of the 23S, 16S, and 5S rRNA genes "
           "and at least 18 tRNAs")
MQ_TEXT = "Many fragments with little to no review of assembly other than reporting of standard assembly statistics"
NCBI_MISSING = "missing"
ENA_MISSING = "missing: third party data"

MAG_COLUMNS = [
    "isolate", "job", "bin", "status", "status_reason", "ncbi", "ena", "todo",
    "slice", "habitat", "runs", "source_biosamples", "source_bioprojects",
    "tier", "completeness", "contamination", "nuclear_rrna", "coverage",
    "genome_bp", "nuclear_bp", "plastid_bp", "mito_bp", "contigs", "n50", "gc", "n_pct",
    "call", "novel_candidate", "first_genome", "ani_call", "ani", "ani_organism",
    "organism_proposed", "organism_ncbi", "organism_ena", "ena_taxid", "name_rank", "name_basis", "lineage",
    "metagenome", "collection_date", "geo_loc_name", "lat_lon", "depth", "isolation_source",
    "env_broad_scale", "env_local_scale", "env_medium", "platform", "instrument_model",
    "derep_group", "same_species_as", "derep_report", "needs_review", "provenance",
]
CHECK_COLUMNS = ["isolate", "job", "bin", "archive", "level", "check", "detail"]
OVERRIDE_COLUMNS = ["job", "bin", "isolate", "status", "organism_ncbi", "organism_ena", "ena_taxid",
                    "collection_date", "geo_loc_name", "lat_lon", "depth", "isolation_source",
                    "env_broad_scale", "env_local_scale", "env_medium", "metagenome", "note"]
META_FIELDS = ["collection_date", "geo_loc_name", "lat_lon", "depth", "isolation_source",
               "env_broad_scale", "env_local_scale", "env_medium", "metagenome"]
MANDATORY = ["collection_date", "geo_loc_name", "lat_lon", "isolation_source",
             "env_broad_scale", "env_local_scale", "env_medium"]


def _f(v) -> float | None:
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


@dataclass
class Mag:
    key: str
    job: str
    bin: str
    row: dict
    jobinfo: object
    isolate: str = ""
    status: str = "include"
    reason: str = ""
    files: object = None
    clean: fa.CleanResult | None = None
    excluded_organelle: int = 0
    fingerprint: str = ""
    meta: dict = field(default_factory=dict)
    prov: dict = field(default_factory=dict)
    names: dict = field(default_factory=dict)
    checks: list = field(default_factory=list)
    derep_group: str = ""
    same_as: str = ""
    derep_report: dict = field(default_factory=dict)   # ANI line -> isolates grouped with this MAG

    def check(self, archive: str, level: str, name: str, detail: str = "") -> None:
        self.checks.append({"isolate": self.isolate, "job": self.job, "bin": self.bin, "archive": archive,
                            "level": level, "check": name, "detail": detail})

    def failed(self, archive: str) -> list[dict]:
        return [c for c in self.checks if c["level"] == FAIL and c["archive"] in (archive, BOTH)]

    def warned(self, archive: str) -> list[dict]:
        return [c for c in self.checks if c["level"] == WARN and c["archive"] in (archive, BOTH)]


# --------------------------------------------------------------------------- selection


def _select(m: Mag, cfg: Config) -> None:
    s, r = cfg.select, m.row
    if m.key in s["exclude"]:
        m.status, m.reason = "skip", "excluded in submission.toml"
    elif m.jobinfo.slice in s["exclude_slices"] or r.get("slice") in s["exclude_slices"]:
        m.status, m.reason = "skip", f"slice {r.get('slice') or m.jobinfo.slice} is excluded (positive controls)"
    elif r.get("call") in ("rejected", "host", "not_algal"):
        m.status, m.reason = "skip", f"call is {r.get('call')}"
    elif r.get("algal") != "yes":
        m.status, m.reason = "skip", "not shown to be an alga"
    elif r.get("ani_call") == "known_species" and not s["include_known_species"]:
        m.status, m.reason = "skip", f"species already has a published genome ({r.get('ani_organism') or r.get('ani_ref')})"
    elif r.get("needs_review") and not s["include_review"] and m.key not in s["approve"]:
        m.status, m.reason = "hold", f"flagged for review: {r.get('needs_review')}"


def _fingerprint(contigs) -> str:
    """Identity of a bin's nuclear contigs: order, names and case do not matter."""
    h = hashlib.sha1()
    for d in sorted(hashlib.sha1(c.seq.encode()).hexdigest() for c in contigs):
        h.update(d.encode())
    return h.hexdigest()[:16]


def _registry(out: Path) -> dict[str, str]:
    return {f"{r['job']}:{r['bin']}": r["isolate"] for r in read_tsv(out / "isolates.tsv")
            if r.get("job") and r.get("isolate")}


def _assign(mags: list[Mag], reg: dict[str, str], prefix: str) -> dict[str, str]:
    used = set(reg.values())
    nums = [int(m.group(1)) for v in used if (m := re.match(rf"^{re.escape(prefix)}(\d+)$", v))]
    nxt = max(nums, default=0) + 1
    for m in mags:
        if m.key in reg:
            m.isolate = reg[m.key]
            continue
        while f"{prefix}{nxt:04d}" in used:
            nxt += 1
        m.isolate = f"{prefix}{nxt:04d}"
        used.add(m.isolate)
        reg[m.key] = m.isolate
        nxt += 1
    return reg


# --------------------------------------------------------------------------- per MAG


def _load_sequences(m: Mag, cfg: Config, pilot: Pilot) -> None:
    f = bin_files(pilot, m.job, m.bin)
    m.files = f
    if f.missing():
        m.check(BOTH, FAIL, "fasta_found", f"no {m.bin}.nuclear.fa under {pilot.results / m.job / 'qc' / 'euk_qc'} "
                                           "(job not archived, or euk_qc ran without FASTA output)")
        return
    contigs = fa.read_fasta(f.nuclear)
    m.fingerprint = _fingerprint(contigs)
    if cfg.select["organelles"]:
        for p, loc in ((f.plastid, "chloroplast"), (f.mitochondrion, "mitochondrion")):
            if p:
                contigs += fa.read_fasta(p, loc)
        if cfg.select["paired_organelles"]:
            for p, loc in ((f.paired_plastid, "chloroplast"), (f.paired_mitochondrion, "mitochondrion")):
                if p:
                    contigs += fa.read_fasta(p, loc)
    res = fa.clean(contigs, int(cfg.select["min_contig_bp"]))
    m.clean = res
    m.check(BOTH, PASS, "fasta_found", f.nuclear.name)
    for p in res.problems:
        m.check(BOTH, FAIL, "fasta_characters", p)
    if res.dropped_short:
        m.check(BOTH, WARN, "short_contigs_dropped",
                f"{res.dropped_short} contigs under {cfg.select['min_contig_bp']} bp ({res.dropped_short_bp:,} bp) left out")
    if res.trimmed or res.dropped_all_n:
        m.check(BOTH, WARN, "terminal_n_trimmed",
                f"{res.trimmed} contigs trimmed ({res.trimmed_bp:,} N), {res.dropped_all_n} all-N contigs dropped")
    if res.duplicate_ids:
        m.check(BOTH, WARN, "duplicate_contig_names", f"{res.duplicate_ids} repeated names (all contigs are renamed)")
    if res.duplicate_seqs:
        m.check(BOTH, WARN, "duplicate_sequences", f"{res.duplicate_seqs} contigs identical to another one")
    if res.n_fraction > 0.05:
        m.check(BOTH, WARN, "n_content", f"{100 * res.n_fraction:.1f}% N")
    size = res.bp
    if size < int(cfg.select["min_genome_bp"]):
        m.check(BOTH, FAIL, "genome_size", f"{size:,} bp after cleaning; NCBI asks for at least "
                                           f"{int(cfg.select['min_genome_bp']):,}")
    else:
        m.check(BOTH, PASS, "genome_size", f"{size:,} bp in {len(res.contigs)} contigs")
        ena_size = sum(len(c.seq) for c in res.contigs if not (c.location and not c.circular))
        if ena_size < int(cfg.select["min_genome_bp"]):
            m.check(ENA, FAIL, "genome_size", f"{ena_size:,} bp once the organelle fragments are left out of the ENA FASTA")
    org = [c for c in res.contigs if c.location]
    if org:
        circ = [c for c in org if c.circular]
        frag = [c for c in org if not c.circular]
        detail = f"{len(circ)} circular, {len(frag)} fragmentary organelle contigs"
        m.check(BOTH, PASS, "organelles_labelled", detail)
        if frag:
            m.check(ENA, WARN, "organelle_fragments_left_out",
                    f"{len(frag)} organelle contigs that are not complete circles are not in the ENA FASTA "
                    "(Webin-CLI can only label complete organelles); NCBI keeps them with [location=...]")
            m.excluded_organelle = len(frag)


def _quality_checks(m: Mag, cfg: Config) -> None:
    s, r = cfg.select, m.row
    comp, cont = _f(r.get("completeness")), _f(r.get("contamination"))
    if comp is None or cont is None:
        m.check(BOTH, FAIL, "completeness", "no completeness or contamination from euk_qc")
        return
    if comp >= s["ncbi_min_completeness"] and cont <= s["ncbi_max_contamination"]:
        m.check(NCBI, PASS, "completeness", f"{comp:g}% complete, {cont:g}% contamination")
    else:
        m.check(NCBI, FAIL, "completeness", f"{comp:g}% complete, {cont:g}% contamination; NCBI takes MAGs "
                                            f">= {s['ncbi_min_completeness']:g}% complete, <= {s['ncbi_max_contamination']:g}%")
    if comp >= s["ena_min_completeness"] and cont <= s["ena_max_contamination"]:
        m.check(ENA, PASS, "completeness", f"{comp:g}% complete, {cont:g}% contamination")
    else:
        m.check(ENA, FAIL, "completeness", f"{comp:g}% complete, {cont:g}% contamination; below MIMAG medium quality")
    if r.get("chimera") in ("fail", "failed"):
        m.check(BOTH, FAIL, "chimera", "euk_qc chimera check failed")
    if not r.get("ani_call"):
        m.check(BOTH, WARN, "genome_ani", "no genome ANI against published genomes: run `python -m pilot_runner ani` "
                                          "so a species that already has a genome is not deposited as new")
    elif r.get("ani_call") == "not_assessed":
        hit = (f"; best hit {r.get('ani_organism') or r.get('ani_ref')} at {r.get('ani')}%"
               if r.get("ani") and (r.get("ani_organism") or r.get("ani_ref")) else "")
        m.check(BOTH, WARN, "genome_ani", "genome ANI could not assess most of this MAG (short contigs)" + hit)
    elif "ani_near_cutoff" in (r.get("needs_review") or "") or "ani_near_cutoff" in (r.get("flags") or ""):
        m.check(BOTH, WARN, "genome_ani", f"ANI {r.get('ani')} is near 95%: confirm with skani or FastANI")


def _value(vals: list[tuple[str, str]], fieldname: str, m: Mag,
           fallback: list[tuple[str, str]] = ()) -> tuple[str, str]:
    """The source BioSamples' value (one per run); the shortlist's only when no run has one.
    When the runs of a co-assembly disagree the field is left empty, as genome_uploader does: one
    run's date or coordinates are not the co-assembly's. A value only some runs have is used, with a warning."""
    for group in (vals, fallback):
        good = [(v, p) for v, p in group if v and not is_missing(v)]
        if not good:
            continue
        distinct = list(dict.fromkeys(v for v, _ in good))
        if len(distinct) > 1:
            m.check(BOTH, WARN, f"co-assembly_{fieldname}", f"runs differ: {' | '.join(distinct[:4])}; "
                                                              "left empty, set it in overrides.tsv")
            return "", ""
        if len(good) < len(group):
            m.check(BOTH, WARN, f"co-assembly_{fieldname}", f"only {len(good)} of {len(group)} runs give a value "
                                                              f"({distinct[0]}): confirm it holds for all")
        return good[0]
    return "", ""


def _metadata(m: Mag, cfg: Config, sources: dict[str, dict], accepted: set[str], override: dict) -> None:
    job = m.jobinfo
    runs = job.runs
    src = [sources.get(r, {}) for r in runs]
    sl = [job.run_rows.get(r, {}) or {} for r in runs]
    habitat = job.habitat or m.row.get("habitat", "")
    defaults = dict(HABITAT_DEFAULTS.get(habitat, {}))
    defaults.update(cfg.raw.get("habitat_env", {}).get(habitat, {}))
    meta, prov = {}, {}

    def put(k, v, p):
        meta[k], prov[k] = v, p if v else ""

    put("biosamples", ",".join(dict.fromkeys(x for x in ([s.get("biosample", "") for s in src]
                                                          + [s.get("biosample", "") for s in sl]) if x)), "")
    put("bioprojects", ",".join(dict.fromkeys(x for x in ([s.get("bioproject", "") for s in src]
                                                           + [s.get("bioproject", "") for s in sl]) if x)), "")
    for k in ("collection_date", "depth", "env_broad_scale", "env_local_scale", "env_medium"):
        put(k, *_value([(s.get(k, ""), "source BioSample") for s in src], k, m))
    put("geo_loc_name", *_value([(s.get("geo_loc_name", ""), "source BioSample") for s in src], "geo_loc_name", m,
                                [(s.get("country", ""), "shortlist") for s in sl]))
    put("lat_lon", *_value([(s.get("lat_lon", ""), "source BioSample") for s in src], "lat_lon", m,
                           [(s.get("lat_lon", ""), "shortlist") for s in sl]))
    put("isolation_source", *_value([(s.get("isolation_source", ""), "source BioSample") for s in src],
                                    "isolation_source", m, [(s.get("source", ""), "shortlist") for s in sl]))
    for k in ("env_broad_scale", "env_local_scale", "env_medium"):
        if not meta[k] and defaults.get(k) and not any(c["check"] == f"co-assembly_{k}" for c in m.checks):
            put(k, defaults[k], f"suggested from habitat {habitat}")
    org_src = next((s.get("source_organism") for s in src if s.get("source_organism")), "")
    origin = "source BioSample"
    if not org_src:
        org_src = next((s.get("organism") for s in sl if s.get("organism")), "")
        origin = "shortlist"
    mg, mg_prov = metagenome_for(org_src, habitat, accepted, origin)
    if not mg and defaults.get("metagenome"):
        mg, mg_prov = defaults["metagenome"], f"suggested from habitat {habitat}"
    put("metagenome", mg, mg_prov)
    put("instrument_model", next((s.get("instrument_model") for s in src if s.get("instrument_model")), ""), "")
    put("platform", next((s.get("platform") for s in src if s.get("platform")), "")
        or next((s.get("platform") for s in sl if s.get("platform")), ""), "")
    for k in META_FIELDS:
        if override.get(k):
            put(k, override[k], "overrides.tsv")
    mg, mg_prov = meta["metagenome"], prov["metagenome"]
    m.meta, m.prov = meta, prov
    if len(job.habitats) > 1:
        m.check(BOTH, WARN, "co-assembly_habitat", f"runs from different habitats ({', '.join(job.habitats)}): "
                                                   "no environment terms suggested, and dereplicated on its own")

    # checks
    if not runs:
        m.check(BOTH, FAIL, "source_runs", "the job's SRA runs are unknown (not in the shortlist or pilot.toml)")
    if not any(sources.get(r) for r in runs):
        m.check(BOTH, WARN, "source_metadata", "no fetched source metadata: run `python -m mag_submit fetch-metadata`")
    if not meta["biosamples"]:
        m.check(BOTH, WARN, "source_biosample", "source BioSample unknown")
    for k in MANDATORY:
        v = meta.get(k, "")
        if not v:
            m.check(BOTH, WARN, f"metadata_{k}", "missing: will be sent as 'missing' unless filled in overrides.tsv "
                                                 "or source_metadata.tsv")
        elif prov.get(k, "").startswith("suggested"):
            m.check(BOTH, WARN, f"metadata_{k}", f"{v!r} {prov[k]}: confirm against the source study")
    if meta["collection_date"] and not valid_date(meta["collection_date"]):
        m.check(BOTH, FAIL, "metadata_collection_date", f"{meta['collection_date']!r} is not a date both archives accept "
                                                        "(YYYY, YYYY-MM, YYYY-MM-DD or a range with '/')")
    if meta["lat_lon"] and parse_latlon(meta["lat_lon"]) is None:
        m.check(BOTH, FAIL, "metadata_lat_lon", f"{meta['lat_lon']!r} is not latitude and longitude")
    if not mg:
        m.check(BOTH, FAIL, "metagenome_source", f"no metagenome name for source organism {org_src!r}: "
                                                 "set metagenome in overrides.tsv")
    elif mg not in accepted:
        m.check(ENA, FAIL, "metagenome_source", f"{mg!r} is not on ENA's list of metagenome taxa")
    elif mg_prov.startswith("suggested"):
        m.check(BOTH, WARN, "metagenome_source", f"{mg!r} {mg_prov}")
    cov = _f(m.files.qc.get("nuclear_depth")) if m.files else None
    meta["coverage"] = f"{cov:.1f}" if cov else ""
    if not cov:
        m.check(ENA, FAIL, "coverage", "no nuclear depth in euk_qc's summary.tsv (ENA's manifest needs COVERAGE)")
        m.check(NCBI, WARN, "coverage", "no nuclear depth in euk_qc's summary.tsv")


def _names(m: Mag, override: dict) -> None:
    pl = m.files.placement if m.files else {}
    n = propose(m.row, pl)
    n["organism_ncbi"] = override.get("organism_ncbi", "")
    n["organism_ena"] = override.get("organism_ena", "")
    n["ena_taxid"] = override.get("ena_taxid", "")
    m.names = n
    if not n["organism_proposed"] and not n["organism_ncbi"]:
        m.check(BOTH, FAIL, "organism", "no lineage to name it from")
    if n["organism_ncbi"]:
        if "metagenome" in n["organism_ncbi"].lower():
            m.check(NCBI, FAIL, "organism", "NCBI does not allow 'metagenome' in a MAG's organism name")
        else:
            m.check(NCBI, PASS, "organism", n["organism_ncbi"])
    elif n["organism_proposed"]:
        m.check(NCBI, WARN, "organism", f"proposed {n['organism_proposed']!r}: send ncbi/taxonomy_request.tsv to "
                                        "genomes@ncbi.nlm.nih.gov and put the name NCBI returns in overrides.tsv")
    if n["ena_taxid"]:
        m.check(ENA, PASS, "taxon", f"{n['organism_ena'] or n['organism_ena_proposed']} (taxid {n['ena_taxid']})")
    elif n["organism_ena_proposed"]:
        m.check(ENA, WARN, "taxon", f"look up or request {n['organism_ena_proposed']!r} in ENA's taxonomy and put its "
                                    "taxid in overrides.tsv (genome_uploader can also find it)")


# --------------------------------------------------------------------------- dereplication


def _dereplicate(mags: list[Mag], cfg: Config, log) -> None:
    s = cfg.select
    pool = [m for m in mags if m.status == "include" and m.clean and not m.failed(BOTH)]
    if s["dereplicate"] == "none" or len(pool) < 2:
        return
    fastas = {m.key: m.files.nuclear for m in pool}
    same_ref = {m.key: m.row.get("ani_ref", "") for m in pool if m.row.get("ani_call") == "known_species"}
    lines = sorted(set(s["derep_report_ani"]))
    pairs = derep_mod.pairwise(fastas, min_ani=min([s["derep_min_ani"]] + lines), min_af=s["derep_min_af"],
                               genome_ani_src=cfg.path("genome_ani_src"),
                               log=log)
    if pairs is not None:
        _derep_report(pool, pairs, sorted(set(lines + [s["derep_min_ani"]])), s, log)
        pairs = [p for p in pairs if p[2] >= s["derep_min_ani"]]
    if pairs is None:
        log("dereplication: genome_ani is not importable; MAGs are grouped only by a shared published genome")
        for m in pool:
            m.check(ENA, WARN, "dereplication", "not compared with the other MAGs (genome_ani not installed): "
                                                "ENA wants one MAG per species per habitat")
        pairs = []
    pair_ani = {}
    for a, b, ani, af in pairs:
        pair_ani[(a, b)] = (ani, af)
    gid = derep_mod.groups([m.key for m in pool], pairs, same_ref)
    buckets: dict[tuple, list[Mag]] = {}
    for m in pool:
        biome = (m.jobinfo.habitat or m.row.get("habitat", "")) if s["dereplicate"] == "biome" else ""
        buckets.setdefault((gid[m.key], biome), []).append(m)
    for (g, _), ms in buckets.items():
        # a copy that one archive rejects must not push out one it would take
        best = min(ms, key=lambda x: (len(x.failed(NCBI)) > 0, len(x.failed(ENA)) > 0, -derep_mod.quality(x.row),
                                      -(x.clean.n50() if x.clean else 0), x.isolate))
        for m in ms:
            m.derep_group = best.isolate
            if m is best:
                continue
            ani = pair_ani.get((m.key, best.key)) or pair_ani.get((best.key, m.key))
            why = f"ANI {ani[0]}% over {ani[1]}%" if ani else "same published genome by ANI"
            m.status, m.same_as = "skip", best.isolate
            m.reason = f"same species as {best.isolate} ({why}), which has the better quality score"


def _derep_report(pool: list[Mag], pairs, lines, s, log) -> None:
    """Which MAGs group together at each reporting ANI line, within the same habitat when
    dereplicating by biome. Pairwise ANI only (no catalog grouping): it is a report, not a choice."""
    if not lines:
        return
    by_key = {m.key: m for m in pool}
    for line in lines:
        gid = derep_mod.groups([m.key for m in pool], [p for p in pairs if p[2] >= line], {})
        buckets: dict[tuple, list[Mag]] = {}
        for m in pool:
            biome = (m.jobinfo.habitat or m.row.get("habitat", "")) if s["dereplicate"] == "biome" else ""
            buckets.setdefault((gid[m.key], biome), []).append(m)
        n_groups = len(buckets)
        for ms in buckets.values():
            for m in ms:
                others = sorted(x.isolate for x in ms if x is not m)
                m.derep_report[line] = others
        log(f"dereplication report: {len(by_key)} MAGs form {n_groups} group(s) at {line:g}% ANI")


def _derep_report_text(m: Mag) -> str:
    return "; ".join(f"{line:g}%: " + (",".join(o) if o else "alone")
                     for line, o in sorted(m.derep_report.items()))


# --------------------------------------------------------------------------- outputs


def _claims_hq(r: dict) -> bool:
    """May the deposit call this MAG high quality? euk_qc can grade HQ on completeness relative to the
    lineage's own gene list, while the deposit states the raw figure. The archives (and genome_uploader,
    from completeness, contamination and rRNA_presence) judge by the stated figures, so HQ needs both."""
    comp, cont = _f(r.get("completeness")), _f(r.get("contamination"))
    return qc_tier(r) == "HQ" and comp is not None and comp >= 90 and cont is not None and cont <= 5


def _rrna_for_uploader(m: Mag) -> bool:
    """genome_uploader calls a MAG high quality when it is >= 90% complete, <= 5% contaminated and
    rRNA_presence is True. So rRNA is left out for a MAG with such figures that we do not claim as HQ."""
    comp, cont = _f(m.row.get("completeness")), _f(m.row.get("contamination"))
    would_be_hq = comp is not None and comp >= 90 and cont is not None and cont <= 5
    return bool((m.files.qc.get("nuclear_rrna") or "").strip()) and (_claims_hq(m.row) or not would_be_hq)


def _q(v) -> str:
    x = _f(v)
    return f"{x:g}" if x is not None else ""


def _ncbi_rows(mags: list[Mag], cfg: Config) -> tuple[list[dict], list[dict], list[dict]]:
    p, mt = cfg.project, cfg.methods
    bios, genomes, tax = [], [], []
    for m in mags:
        me, n, r = m.meta, m.names, m.row
        desc = (f"Eukaryotic algal metagenome-assembled genome from SRA run(s) {', '.join(m.jobinfo.runs)}"
                f" ({me.get('bioprojects', '')}); {'third-party data, ' if p['third_party'] else ''}"
                f"{r.get('completeness')}% complete by {mt['completeness_software']}")
        bios.append({
            "sample_name": m.isolate, "sample_title": f"{n['organism_ncbi'] or n['organism_proposed']} MAG {m.isolate}",
            "bioproject_accession": p["ncbi_bioproject"],
            "organism": n["organism_ncbi"] or n["organism_proposed"], "isolate": m.isolate,
            "collection_date": me.get("collection_date") or NCBI_MISSING,
            "env_broad_scale": me.get("env_broad_scale") or NCBI_MISSING,
            "env_local_scale": me.get("env_local_scale") or NCBI_MISSING,
            "env_medium": me.get("env_medium") or NCBI_MISSING,
            "geo_loc_name": me.get("geo_loc_name") or NCBI_MISSING,
            "isolation_source": me.get("isolation_source") or NCBI_MISSING,
            "lat_lon": ncbi_latlon(me.get("lat_lon", "")) or NCBI_MISSING,
            "derived_from": ",".join(m.jobinfo.runs),
            "metagenome_source": me.get("metagenome", ""),
            "sample_type": "metagenomic assembly",
            "depth": me.get("depth", ""),
            "assembly_qual": "High-quality draft genome" if _claims_hq(r) else "Medium-quality draft genome",
            "assembly_software": " ".join(x for x in (mt["assembly_software"], mt["assembly_software_version"]) if x),
            "binning_software": " ".join(x for x in (mt["binning_software"], mt["binning_software_version"]) if x),
            "bin_param": mt["binning_parameters"],
            "compl_score": _q(r.get("completeness")), "compl_software": mt["completeness_software"],
            "contam_score": _q(r.get("contamination")),
            "tax_ident": mt["taxonomic_identity_marker"],
            "description": desc,
        })
        genomes.append({
            "sample_name": m.isolate, "isolate": m.isolate, "organism": n["organism_ncbi"] or n["organism_proposed"],
            "filename": f"{m.isolate}.fsa",
            "assembly_method": mt["assembly_software"], "assembly_method_version": mt["assembly_software_version"],
            "genome_coverage": f"{me['coverage']}x" if me.get("coverage") else "",
            "sequencing_technology": me.get("instrument_model") or me.get("platform", ""),
            "genome_bp": m.clean.bp, "contigs": len(m.clean.contigs), "n50": m.clean.n50(),
            "has_organelles": "yes" if any(c.location for c in m.clean.contigs) else "",
        })
        tax.append({
            "isolate": m.isolate, "proposed_organism": n["organism_proposed"], "rank": n["name_rank"],
            "lineage": n["lineage"], "basis": n["name_basis"],
            "18S_identity": r.get("nuclear_identity", ""), "18S_best_reference": r.get("nuclear_best_ref", ""),
            "plastid_identity": r.get("plastid_identity", ""), "novelty": r.get("novelty", ""),
            "genome_ani": r.get("ani", ""), "closest_genome": r.get("ani_organism", ""),
            "completeness": r.get("completeness", ""),
        })
    return bios, genomes, tax


BIOSAMPLE_COLUMNS = ["sample_name", "sample_title", "bioproject_accession", "organism", "isolate",
                     "collection_date", "env_broad_scale", "env_local_scale", "env_medium", "geo_loc_name",
                     "isolation_source", "lat_lon", "derived_from", "metagenome_source", "sample_type", "depth",
                     "assembly_qual", "assembly_software", "binning_software", "bin_param", "compl_score",
                     "compl_software", "contam_score", "tax_ident", "description"]
NCBI_GENOME_COLUMNS = ["sample_name", "isolate", "organism", "filename", "assembly_method", "assembly_method_version",
                       "genome_coverage", "sequencing_technology", "genome_bp", "contigs", "n50", "has_organelles"]
TAX_COLUMNS = ["isolate", "proposed_organism", "rank", "lineage", "basis", "18S_identity", "18S_best_reference",
               "plastid_identity", "novelty", "genome_ani", "closest_genome", "completeness"]

ENA_FIELDS = [  # (ERC000047 field, unit)
    ("project name", ""), ("sequencing method", ""), ("assembly software", ""), ("assembly quality", ""),
    ("binning software", ""), ("binning parameters", ""), ("completeness software", ""),
    ("completeness score", "%"), ("contamination score", "%"), ("isolation_source", ""), ("collection date", ""),
    ("geographic location (country and/or sea)", ""), ("geographic location (region and locality)", ""),
    ("geographic location (latitude)", "DD"), ("geographic location (longitude)", "DD"),
    ("broad-scale environmental context", ""), ("local environmental context", ""), ("environmental medium", ""),
    ("sample derived from", ""), ("metagenomic source", ""), ("taxonomic identity marker", ""),
    ("investigation type", ""),
]
UPLOADER_COLUMNS = ["genome_name", "genome_path", "accessions", "assembly_software", "binning_software",
                    "binning_parameters", "stats_generation_software", "completeness", "contamination",
                    "genome_coverage", "metagenome", "co-assembly", "broad_environment", "local_environment",
                    "environmental_medium", "rRNA_presence", "NCBI_lineage", "chromosome_level"]
CHROM_COLUMNS = ["genome_name", "contig_name", "chromosome_name", "chromosome_type", "chromosome_topology",
                 "chromosome_location"]


def _ena_sample_sheet(mags: list[Mag], cfg: Config) -> str:
    p, mt = cfg.project, cfg.methods
    cols = ["sample_alias", "tax_id", "scientific_name", "common_name", "sample_title", "sample_description"] \
        + [f for f, _ in ENA_FIELDS]
    lines = ["#checklist_accession\tERC000047", "#unique_name_prefix\t", "\t".join(cols),
             "\t".join(["#units"] + [""] * 5 + [u for _, u in ENA_FIELDS])]
    for m in mags:
        me, n, r = m.meta, m.names, m.row
        ll = parse_latlon(me.get("lat_lon", ""))
        country, region = split_geo(me.get("geo_loc_name", ""))
        tpa = "Third Party Annotation (TPA) " if p["third_party"] else ""
        vals = {
            "sample_alias": m.isolate, "tax_id": n["ena_taxid"],
            "scientific_name": n["organism_ena"] or n["organism_ena_proposed"], "common_name": "",
            "sample_title": f"Metagenome-assembled genome (MAG): {m.isolate}",
            "sample_description": f"This sample represents a {tpa}Metagenome-Assembled Genome (MAG) generated from "
                                  f"the metagenomic run{'s' if len(m.jobinfo.runs) > 1 else ''} "
                                  f"{','.join(m.jobinfo.runs)} of study {me.get('bioprojects', '')}.",
            "project name": p["title"],
            "sequencing method": me.get("instrument_model") or me.get("platform", ""),
            "assembly software": " ".join(x for x in (mt["assembly_software"], mt["assembly_software_version"]) if x),
            "assembly quality": HQ_TEXT if _claims_hq(r) else MQ_TEXT,
            "binning software": " ".join(x for x in (mt["binning_software"], mt["binning_software_version"]) if x),
            "binning parameters": mt["binning_parameters"],
            "completeness software": mt["completeness_software"],
            "completeness score": _q(r.get("completeness")), "contamination score": _q(r.get("contamination")),
            "isolation_source": me.get("isolation_source") or ENA_MISSING,
            "collection date": ena_date(me.get("collection_date", "")) or ENA_MISSING,
            "geographic location (country and/or sea)": country or ENA_MISSING,
            "geographic location (region and locality)": region,
            "geographic location (latitude)": deg(ll[0]) if ll else ENA_MISSING,
            "geographic location (longitude)": deg(ll[1]) if ll else ENA_MISSING,
            "broad-scale environmental context": me.get("env_broad_scale") or ENA_MISSING,
            "local environmental context": me.get("env_local_scale") or ENA_MISSING,
            "environmental medium": me.get("env_medium") or ENA_MISSING,
            "sample derived from": ",".join(x for x in me.get("biosamples", "").split(",") if x)
                                   or ",".join(m.jobinfo.runs),
            "metagenomic source": me.get("metagenome", ""),
            "taxonomic identity marker": mt["taxonomic_identity_marker"],
            "investigation type": "metagenome-assembled genome",
        }
        lines.append("\t".join(str(vals.get(c, "")).replace("\t", " ") for c in cols))
    return "\n".join(lines) + "\n"


def _ena_chromosomes(m: Mag, named) -> list[dict]:
    out, count = [], {"chloroplast": 0, "mitochondrion": 0}
    for name, c in named:
        if c.location and c.circular:
            count[c.location] += 1
            base = "PT" if c.location == "chloroplast" else "MT"
            out.append({"genome_name": m.isolate, "contig_name": name,
                        "chromosome_name": base if count[c.location] == 1 else f"{base}{count[c.location]}",
                        "chromosome_type": "chromosome", "chromosome_topology": "circular",
                        "chromosome_location": "Chloroplast" if c.location == "chloroplast" else "Mitochondrion"})
    return out


def _manifest(m: Mag, cfg: Config, fasta: Path, chrom_list: Path | None) -> str:
    p, mt = cfg.project, cfg.methods
    tpa = "Third Party Annotation (TPA) " if p["third_party"] else ""
    runs = m.jobinfo.runs
    lines = [
        ("STUDY", p["ena_study"] or "<your ENA study accession>"),
        ("SAMPLE", m.names.get("ena_sample", "") or m.isolate),
        ("ASSEMBLYNAME", m.isolate),
        ("ASSEMBLY_TYPE", "Metagenome-Assembled Genome (MAG)"),
        ("COVERAGE", m.meta.get("coverage", "")),
        ("PROGRAM", " ".join(x for x in (mt["assembly_software"], mt["assembly_software_version"]) if x)),
        ("PLATFORM", m.meta.get("instrument_model") or m.meta.get("platform", "")),
        ("MOLECULETYPE", "genomic DNA"),
        ("DESCRIPTION", f"This is a {tpa}MAG of a eukaryotic alga from the metagenomic run"
                        f"{'s' if len(runs) > 1 else ''} {','.join(runs)}."),
        ("RUN_REF", ",".join(runs)),
        ("FASTA", str(fasta.resolve())),
    ]
    if chrom_list:
        lines.append(("CHROMOSOME_LIST", str(chrom_list.resolve())))
    if p["third_party"]:
        lines.append(("TPA", "true"))
    return "".join(f"{k}\t{v}\n" for k, v in lines)


def _todo(m: Mag, archive: str) -> str:
    return "; ".join(sorted({c["check"] for c in m.warned(archive)}))


def _mag_row(m: Mag) -> dict:
    r, me, n = m.row, m.meta, m.names
    c = m.clean
    def arch(a):
        if m.status != "include":
            return ""
        f = m.failed(a)
        return "no: " + "; ".join(sorted({x["check"] for x in f})) if f else "yes"
    return {
        "isolate": m.isolate, "job": m.job, "bin": m.bin, "status": m.status, "status_reason": m.reason,
        "ncbi": arch(NCBI), "ena": arch(ENA),
        "todo": "; ".join(x for x in (f"ncbi: {_todo(m, NCBI)}" if _todo(m, NCBI) else "",
                                      f"ena: {_todo(m, ENA)}" if _todo(m, ENA) else "") if x),
        "slice": m.jobinfo.slice or r.get("slice", ""), "habitat": m.jobinfo.habitat or r.get("habitat", ""),
        "runs": ",".join(m.jobinfo.runs), "source_biosamples": me.get("biosamples", ""),
        "source_bioprojects": me.get("bioprojects", ""),
        "tier": qc_tier(r), "completeness": r.get("completeness", ""),
        "contamination": r.get("contamination", ""),
        "nuclear_rrna": m.files.qc.get("nuclear_rrna", "") if m.files else "", "coverage": me.get("coverage", ""),
        "genome_bp": c.bp if c else "", "nuclear_bp": c.bp_of("") if c else "",
        "plastid_bp": c.bp_of("chloroplast") if c else "", "mito_bp": c.bp_of("mitochondrion") if c else "",
        "contigs": len(c.contigs) if c else "", "n50": c.n50() if c else "",
        "gc": f"{c.gc:.1f}" if c and c.bp else "", "n_pct": f"{100 * c.n_fraction:.2f}" if c and c.bp else "",
        "call": r.get("call", ""), "novel_candidate": r.get("novel_candidate", ""),
        "first_genome": r.get("first_genome", ""), "ani_call": r.get("ani_call", ""), "ani": r.get("ani", ""),
        "ani_organism": r.get("ani_organism", ""),
        **{k: n.get(k, "") for k in ("organism_proposed", "organism_ncbi", "organism_ena", "ena_taxid",
                                     "name_rank", "name_basis", "lineage")},
        **{k: me.get(k, "") for k in ("metagenome", "collection_date", "geo_loc_name", "lat_lon", "depth",
                                      "isolation_source", "env_broad_scale", "env_local_scale", "env_medium",
                                      "platform", "instrument_model")},
        "derep_group": m.derep_group, "same_species_as": m.same_as, "derep_report": _derep_report_text(m),
        "needs_review": r.get("needs_review", ""),
        "provenance": "; ".join(f"{k}: {v}" for k, v in m.prov.items() if v),
    }


@dataclass
class BuildResult:
    out: Path
    mags: list[Mag]
    ncbi: list[Mag]
    ena: list[Mag]
    considered: int
    skipped_tier: int


def build(cfg: Config, pilot: Pilot, *, write_fasta: bool = True, log=print) -> BuildResult:
    out = cfg.path("out") or pilot.data / "submission"
    out.mkdir(parents=True, exist_ok=True)
    rows = pilot.bins()
    tiers = set(cfg.select["tiers"])
    nuclear = [r for r in rows if r.get("kind") == "nuclear_bin"]
    cand = [r for r in nuclear if qc_tier(r) in tiers]
    sources = {r["run"]: r for r in read_tsv(out / "source_metadata.tsv") if r.get("run")}
    overrides = {}
    for r in read_tsv(out / "overrides.tsv"):
        if r.get("job") and r.get("bin"):
            overrides[f"{r['job']}:{r['bin']}"] = r
        if r.get("isolate"):
            overrides[r["isolate"]] = r
    accepted = ena_metagenomes()

    prints = {f"{r['job']}:{r['bin']}": r.get("nuclear_sha1", "") for r in read_tsv(out / "isolates.tsv")
              if r.get("job")}

    mags = []
    for r in cand:
        key = f"{r['job']}:{r['bin']}"
        m = Mag(key, r["job"], r["bin"], r, job_for(pilot, r["job"], r))
        _select(m, cfg)
        mags.append(m)
    reg = _assign([m for m in mags if m.status in ("include", "hold")], _registry(out),
                  cfg.project["isolate_prefix"])
    for m in mags:
        ov = overrides.get(m.key) or overrides.get(m.isolate) or {}
        st = (ov.get("status") or "").strip().lower()
        if st in ("include", "skip", "hold"):
            if st == "include" and m.status != "include":
                m.reason = f"included by overrides.tsv (was: {m.reason})"
                if not m.isolate:
                    _assign([m], reg, cfg.project["isolate_prefix"])
            elif st != m.status:
                m.reason = f"set to {st} in overrides.tsv"
            m.status = st
        if m.status == "skip" and not m.isolate:
            continue
        _load_sequences(m, cfg, pilot)
        if m.clean is None:
            continue
        old = prints.get(m.key, "")
        if old and old != m.fingerprint:
            m.check(BOTH, FAIL, "bin_changed", f"{m.key} holds other contigs than when {m.isolate} was assigned (the "
                                               "job was run again?). Check that it is the same organism and that its "
                                               "overrides.tsv row still fits, then clear its nuclear_sha1 cell in "
                                               "isolates.tsv; otherwise give it a new isolate name there")
        else:
            prints[m.key] = m.fingerprint
        _quality_checks(m, cfg)
        _metadata(m, cfg, sources, accepted, ov)
        _names(m, ov)
    _dereplicate(mags, cfg, log)

    final = [m for m in mags if m.status == "include" and m.clean is not None]
    ncbi = [m for m in final if not m.failed(NCBI)]
    ena = [m for m in final if not m.failed(ENA)]

    # --- tables
    listed = [m for m in mags if m.isolate]
    listed.sort(key=lambda m: m.isolate)
    write_tsv(out / "mags.tsv", MAG_COLUMNS, [_mag_row(m) for m in listed]
              + [_mag_row(m) for m in mags if not m.isolate])
    write_tsv(out / "checks.tsv", CHECK_COLUMNS, [c for m in listed for c in m.checks])
    write_tsv(out / "isolates.tsv", ["isolate", "job", "bin", "nuclear_sha1"],
              sorted(({"isolate": v, "job": k.split(":", 1)[0], "bin": k.split(":", 1)[1],
                       "nuclear_sha1": prints.get(k, "")} for k, v in reg.items()),
                     key=lambda x: x["isolate"]))
    if not (out / "overrides.tsv").exists():
        write_tsv(out / "overrides.tsv", OVERRIDE_COLUMNS,
                  [{"job": m.job, "bin": m.bin, "isolate": m.isolate} for m in listed if m.status != "skip"])

    # --- NCBI
    ncbi_dir, ena_dir = out / "ncbi", out / "ena"
    if write_fasta:
        # a MAG no longer taken must not stay in the folders that are uploaded
        for d, pats in ((ncbi_dir / "fasta", ("*.fsa", "*.tmp")), (ena_dir / "fasta", ("*.fasta.gz", "*.tmp")),
                        (ena_dir / "manifests", ("*.manifest", "*.chromosome_list.txt.gz", "*.tmp"))):
            for pat in pats:
                for f in d.glob(pat):
                    f.unlink()
    bios, genomes, tax = _ncbi_rows(ncbi, cfg)
    write_tsv(ncbi_dir / "biosample_MIMAG.6.0.tsv", BIOSAMPLE_COLUMNS, bios)
    write_tsv(ncbi_dir / "genomes.tsv", NCBI_GENOME_COLUMNS, genomes)
    write_tsv(ncbi_dir / "taxonomy_request.tsv", TAX_COLUMNS, tax)
    # --- ENA
    write_text(ena_dir / "samples_ERC000047.tsv", _ena_sample_sheet(ena, cfg))
    uploader, chroms, cmap = [], [], []
    for m in final:
        named = fa.renamed(m.clean, m.isolate)
        for name, c in named:
            cmap.append({"isolate": m.isolate, "contig": name, "original": c.id, "file": c.source,
                         "location": c.location or "nuclear", "circular": "yes" if c.circular else "",
                         "bp": len(c.seq), "ncbi": "yes" if m in ncbi else "",
                         "ena": "yes" if (m in ena and not (c.location and not c.circular)) else ""})
        if write_fasta and m in ncbi:
            fa.write_ncbi(ncbi_dir / "fasta" / f"{m.isolate}.fsa", named, m.jobinfo.runs)
        if m in ena:
            ena_named = [(n, c) for n, c in named if not (c.location and not c.circular)]
            fpath = ena_dir / "fasta" / f"{m.isolate}.fasta.gz"
            ch = _ena_chromosomes(m, ena_named)
            clist = None
            if write_fasta:
                fa.write_ena(fpath, ena_named)
                if ch:
                    import gzip
                    clist = ena_dir / "manifests" / f"{m.isolate}.chromosome_list.txt.gz"
                    clist.parent.mkdir(parents=True, exist_ok=True)
                    with gzip.open(clist, "wt", encoding="ascii", newline="\n") as fh:
                        for x in ch:
                            fh.write(f"{x['contig_name']}\t{x['chromosome_name']}\t"
                                     f"{x['chromosome_topology']}-{x['chromosome_type']}\t{x['chromosome_location']}\n")
            chroms += ch
            if write_fasta:
                write_text(ena_dir / "manifests" / f"{m.isolate}.manifest", _manifest(m, cfg, fpath, clist))
            mt = cfg.methods
            uploader.append({
                "genome_name": m.isolate, "genome_path": str(fpath.resolve()),
                "accessions": ",".join(m.jobinfo.runs),
                "assembly_software": " ".join(x for x in (mt["assembly_software"], mt["assembly_software_version"]) if x),
                "binning_software": " ".join(x for x in (mt["binning_software"], mt["binning_software_version"]) if x),
                "binning_parameters": mt["binning_parameters"], "stats_generation_software": mt["completeness_software"],
                "completeness": _q(m.row.get("completeness")), "contamination": _q(m.row.get("contamination")),
                "genome_coverage": m.meta.get("coverage", ""), "metagenome": m.meta.get("metagenome", ""),
                "co-assembly": "True" if len(m.jobinfo.runs) > 1 else "False",
                "broad_environment": m.meta.get("env_broad_scale") or ENA_MISSING,
                "local_environment": m.meta.get("env_local_scale") or ENA_MISSING,
                "environmental_medium": m.meta.get("env_medium") or ENA_MISSING,
                "rRNA_presence": "True" if _rrna_for_uploader(m) else "False",
                "NCBI_lineage": m.names.get("ena_taxid") or m.names.get("lineage", ""),
                "chromosome_level": "True" if ch else "False",
            })
    write_tsv(ena_dir / "genome_uploader.tsv", UPLOADER_COLUMNS, uploader)
    write_tsv(ena_dir / "chromosome_info.tsv", CHROM_COLUMNS, chroms)
    write_tsv(out / "contig_map.tsv", ["isolate", "contig", "original", "file", "location", "circular", "bp",
                                       "ncbi", "ena"], cmap)
    res = BuildResult(out, mags, ncbi, ena, len(nuclear), len(nuclear) - len(cand))
    write_text(out / "SUMMARY.md", summary_md(res, cfg, write_fasta))
    return res


def summary_md(res: BuildResult, cfg: Config, wrote_fasta: bool) -> str:
    mags = res.mags
    inc = [m for m in mags if m.status == "include"]
    hold = [m for m in mags if m.status == "hold"]
    skip = [m for m in mags if m.status == "skip"]
    reasons: dict[str, int] = {}
    for m in skip:
        k = "same species as a better MAG (dereplication)" if m.same_as else \
            re.split(r" \(|:", m.reason)[0].strip()
        reasons[k] = reasons.get(k, 0) + 1
    todo_n: dict[str, int] = {}
    for m in inc:
        for c in m.checks:
            if c["level"] == WARN:
                todo_n[c["check"]] = todo_n.get(c["check"], 0) + 1
    fails: dict[str, int] = {}
    for m in inc:
        for c in m.checks:
            if c["level"] == FAIL:
                fails[f"{c['check']} ({c['archive']})"] = fails.get(f"{c['check']} ({c['archive']})", 0) + 1
    L = ["# MAG submission package", "",
         f"Built {time.strftime('%Y-%m-%d %H:%M')}. Nothing has been submitted: these files are for review and upload by hand.",
         "", f"- Nuclear bins in the pilot report: {res.considered} ({res.skipped_tier} below the tiers "
             f"{', '.join(cfg.select['tiers'])})",
         f"- Taken: **{len(inc)}** · held for review: **{len(hold)}** · left out: **{len(skip)}**",
         f"- Ready for **NCBI**: {len(res.ncbi)} (MAGs at least {cfg.select['ncbi_min_completeness']:g}% complete)",
         f"- Ready for **ENA**: {len(res.ena)} (MIMAG medium quality or better)", ""]
    compared = [m for m in mags if m.derep_report]
    rep_lines = sorted({line for m in compared for line in m.derep_report})
    if rep_lines:
        def n_groups(line):
            seen, n = set(), 0
            for m in compared:
                if m.isolate in seen:
                    continue
                n += 1
                seen.add(m.isolate)
                seen.update(m.derep_report.get(line, []))
            return n
        L += [f"- Dereplication: {len(compared)} MAGs compared by pairwise ANI form "
              + ", ".join(f"{n_groups(line)} groups at {line:g}%" for line in rep_lines)
              + f". One MAG per group at {cfg.select['derep_min_ani']:g}% is taken. No ANI species line is "
              "established for eukaryotes, so each line is reported (`derep_report` in mags.tsv).", ""]
    if not wrote_fasta:
        L += ["FASTA files were not written (--dry-run).", ""]
    if reasons:
        L += ["## Left out", "", "| Reason | MAGs |", "|---|---|"] + \
             [f"| {k} | {v} |" for k, v in sorted(reasons.items(), key=lambda x: -x[1])] + [""]
    if hold:
        L += ["## Held for review", "", "Approve one with `approve = [\"job:bin\"]` in submission.toml, or "
              "`status` include in overrides.tsv.", "", "| Isolate | Job:bin | Why |", "|---|---|---|"] + \
             [f"| {m.isolate} | {m.key} | {m.reason} |" for m in hold] + [""]
    if fails:
        L += ["## Blocking problems in taken MAGs", "", "| Check (archive) | MAGs |", "|---|---|"] + \
             [f"| {k} | {v} |" for k, v in sorted(fails.items(), key=lambda x: -x[1])] + [""]
    if todo_n:
        L += ["## Still to do before upload", "", "| Check | MAGs |", "|---|---|"] + \
             [f"| {k} | {v} |" for k, v in sorted(todo_n.items(), key=lambda x: -x[1])] + [""]
    L += ["See `checks.tsv` for every check per MAG and `mags.tsv` for the full table. "
          "The README of `mag_submit` has the upload steps."]
    return "\n".join(L) + "\n"
