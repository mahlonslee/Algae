"""Configuration: one TOML file, with defaults for everything that has a sensible one.

See `pilot.example.toml` for the annotated version. Command templates are lists of
strings, one argument per item, so paths with spaces (such as C:\\LLM Projects) need no
quoting. Placeholders in braces, such as {out} or {threads}, are filled in per step.
"""

from __future__ import annotations

import copy
import os
import sys
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

DEFAULTS: dict = {
    "paths": {
        "shortlist": "",          # algae_pilot_shortlist.csv
        "work": "",               # fast scratch (NVMe): FASTQ, graph, intermediate files
        "data": "",               # big slow disk: .sra cache, results, state, logs
        "sra_cache": "",          # default <data>/sra
        "euk_qc_src": "",         # folder holding the euk_qc package (…/euk_qc/src), if not pip-installed
        "markers_src": "",        # folder holding algae_markers (…/marker_placement/src), if not pip-installed
        "host_filter_src": "",    # folder holding host_filter (…/host_filter/src), if not pip-installed
        "genome_ani_src": "",     # folder holding genome_ani (…/genome_ani/src), if not pip-installed
    },
    "run": {
        "cap_gbp": 10.0,              # read cap per job (summed over runs in a co-assembly); the ceiling for every job
        # A read cap for each job (readcap.py); none of these ever raises a job above cap_gbp.
        "target_cov": 0.0,            # stop reading at this estimated coverage of the dominant alga (40 is the forecast's choice); 0 = off
        "depth_min_gbp": 1.0,         # the depth target never asks for fewer reads than this
        "depth_target_skip_slices": ["E_positive_control"],  # slices always read to cap_gbp
        "job_cap_gbp": {},            # job name (accession or co_<set>) -> Gbp, e.g. SRR29605924 = 1.5
        "threads": 24,
        "max_ram_gb": 46,
        "fetch_ahead": 1,             # jobs downloaded ahead of the one being assembled
        "stream_above_cap_factor": 1.15,  # runs bigger than cap x this are streamed (first N reads), not prefetched
        "fastq_gb_per_gbp": 2.4,      # disk estimate for uncompressed FASTQ
        "sra_gb_per_gbp": 0.6,        # disk estimate for a .sra file
        "assembly_scratch_gb": 60,    # disk kept free for the graph and solver of the job being assembled
        "min_free_work_gb": 20,       # never let the scratch disk drop below this
        "min_free_data_gb": 50,
        "keep_sra": True,
        "keep_fastq": False,
        # Adapter trimming (commands.trim: fastp, or cutadapt on Windows) at the end of the fetch
        # step, before assembly. Off by default: it changes the reads, so the assembly differs from
        # an untrimmed run. Paired runs only. false = never; true = every run; "auto" = trim a run
        # when a quick check of its first adapter_check_pairs read pairs, with the same command,
        # removes at least adapter_trim_min_pct % of their bases.
        "adapter_trim": False,
        "adapter_trim_jobs": [],      # job names always trimmed, whatever adapter_trim says
        "adapter_check_pairs": 200000,
        # 5 %: SRR31784488 loses 14.5 % (trimming cut assembly memory 39 %), SRR7479581 3.0 % (small
        # gain), coral SRR10571397 0.2 %. Set from these three samples only (lane 5, 2026-12-22).
        "adapter_trim_min_pct": 5.0,
        "keep_graph": False,
        "keep_work": False,
        "keep_failed_work": False,    # never delete a failed job's finished steps, even when short of space
        "stop_after_same_failures": 3,  # stop the batch when this many jobs in a row fail at the same step (0 = never)
        "skip_single_end": True,
        "include_slices": [],         # empty = all
        "prevent_sleep": True,
        "ram_wait_minutes": 20,       # wait this long for free RAM before an assembly, then go ahead
        # Assembler memory cap (ramcap.py). bm-graph's --max-ram-gb alone does not hold it.
        "ram_guard": True,            # predict the peak from the k=19 count, watch, lower the read cap
        "ram_target_fraction": 0.9,   # aim the predicted peak at max_ram_gb x this (46 -> 41.4 GB)
        "ram_hard_limit": True,       # Windows: hard commit limit of max_ram_gb on the assembler's job object
        "min_cap_gbp": 4.0,           # never lower a job's read cap below this
        "ram_retries": 3,             # restarts at a lower read cap per assembly attempt
        "ram_backoff": 0.7,           # cap x this after an overrun when no k=19 count was seen
        "ram_over_growth": 1.15,      # an overrun is stopped at the cap, before its peak: assume the peak is this
                                      # much higher (SRR31784488 went over at 10 and 8.75 Gbp, fit at 7.75)
        "ram_gb_per_gbp": 1.9,        # model: peak = max(floor x Gbp, a x Gbp + b x S + c x S^2), S = solid k=19 k-mers [billions]
        "ram_gb_per_billion_solid": 0.0,
        "ram_gb_per_billion_solid_sq": 43.6,
        "ram_floor_gb_per_gbp": 2.75,
        "solid_kmer_exponent": 0.95,  # solid k-mers ~ bases ** this when the cap comes down
        "disk_wait_hours": 6,         # wait this long for disk space to free up before failing a job
        "stop_file": "STOP",          # create <data>/STOP to stop cleanly after the current step
    },
    "network": {
        "check_hosts": ["www.ncbi.nlm.nih.gov", "sra-pub-run-odp.s3.amazonaws.com"],
        "retries": 4,                 # failures with the network up, per download step
        "backoff_s": 60,
        "offline_wait_hours": 12,     # how long to wait for the connection to come back
        "poll_s": 60,
    },
    "timeouts_hours": {
        "fetch": 12, "assemble": 36, "bin": 24, "qc": 24, "place": 12, "archive": 6,
    },
    "tools": {
        "python": "",                 # default: the Python running the runner
        "prefetch": "prefetch",
        "fasterq_dump": "fasterq-dump",
        "fastq_dump": "fastq-dump",
        "bm_graph": "bm-graph",
        "fastp": "fastp",
        "diamond": "diamond",
    },
    "env": {},                        # extra environment for every tool
    "commands": {
        "prefetch": ["{prefetch}", "{acc}", "--output-directory", "{sra_dir}",
                     "--max-size", "100g", "--resume", "yes"],
        "fasterq_dump": ["{fasterq_dump}", "{sra_file}", "--split-3", "--outdir", "{out}",
                         "--temp", "{tmp}", "--threads", "{fetch_threads}", "--skip-technical"],
        "probe": ["{fastq_dump}", "--skip-technical", "-X", "{probe_spots}", "-Z", "{acc}"],
        "stream": ["{fastq_dump}", "--split-3", "--skip-technical", "-X", "{max_spots}",
                   "--outdir", "{out}", "{acc}"],
        "assemble": ["{bm_graph}", "--out", "{out}", "--threads", "{threads}", "--pairs", "{pairs}",
                     "--max-bases", "{max_bases}", "--max-ram-gb", "{max_ram_gb}"],
        "assemble_single": [],
        # [run] adapter_trim: adapters only (-Q: no quality filter, -G: no poly-G trim), Nextera and
        # TruSeq found from the pair overlap; {json} keeps fastp's report beside the reads.
        # On Windows, where fastp has no official build, cutadapt (pip) does the same job:
        #   trim = ['{python}', '-m', 'cutadapt', '-j', '{trim_threads}',
        #           '-a', 'CTGTCTCTTATACACATCT', '-a', 'AGATCGGAAGAGC',
        #           '-A', 'CTGTCTCTTATACACATCT', '-A', 'AGATCGGAAGAGC', '-m', '15',
        #           '--json', '{json}', '-o', '{o1}', '-p', '{o2}', '{r1}', '{r2}']
        "trim": ["{fastp}", "-i", "{r1}", "-I", "{r2}", "-o", "{o1}", "-O", "{o2}",
                 "--detect_adapter_for_pe", "-Q", "-G", "-w", "{trim_threads}",
                 "-j", "{json}", "-h", "{html}"],
        "bin": ["{python}", "-m", "opus_onephase.run", "--tier", "{graph}", "--out", "{out}",
                "--no-uemb", "--algae"],
        "diamond": ["{diamond}", "blastx", "-q", "{query}", "-d", "{diamond_db}", "-o", "{out}",
                    "--threads", "{threads}", "--range-culling", "-F", "15", "--top", "10",
                    "--evalue", "1e-5", "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
                    "qstart", "qend", "evalue", "bitscore", "staxids"],
        "tiara": [],                  # optional, e.g. ["C:\\envs\\tiara\\Scripts\\tiara.exe", "-i", "{query}", "-o", "{out}", "-m", "1000", "-t", "{threads}", "--probabilities"]
        "markers": [],                # optional, must write marker<TAB>contig<TAB>start<TAB>end to {out}
        "rrna": [],                   # optional, GFF3, contig<TAB>type or a euk_qc scan-rrna folder to {out}
        "rrna_links": [],             # optional, euk_qc link-rrna to {out}; also gets {graph} and {solver_dir}
        "reference_markers": [],      # optional, a eukaryota_odb12 marker table (or folder of them) to {out}:
                                      # reported beside the grade for comparison with other catalogues
        "eukcc": [],                  # optional, EukCC 2 eukcc.tsv to {out} (Linux, over ~16 GB RAM;
                                      # `eukcc folder --no_merge`); reported, not graded
    },
    "stage_env": {"bin": {}, "qc": {}, "place": {}, "assemble": {}, "fetch": {}},
    "qc": {
        "min_bin_mb": 2.0,            # bins below this skip the eukaryote check (bacteria-sized or fragments)
        "organelles": True,           # type circles and small bins as plastid/mitochondrion, pair with a nuclear bin
        "organelle_min_kb": 5.0,      # smaller non-circular bins are not organelle candidates
        "diamond_db": "",
        "taxdump": "",
        "lineages": "",
        "organelle_subjects": "",
        "marker_list": "",
        "markers_format": "busco",    # euk_qc scan-markers writes BUSCO-style tables; "generic" for marker<TAB>contig lists
        "reference_markers_format": "busco",
        "euk_qc_config": "",
        "extra_args": [],
        "place_tiers": ["HQ", "MQ", "LQ", "unscored"],
        # Cloud QC (remote_qc.py): the PC writes a request package to remote_outbox and moves on
        # to the next job; a Claude cloud session runs DIAMOND, the markers and euk_qc and puts
        # the result in remote_inbox; the job then finishes. remote_wait_minutes: after the last
        # job, how long to keep checking the inbox for results still out (0 = exit; a later run
        # takes them in).
        "remote": False,
        "remote_outbox": "",
        "remote_inbox": "",
        "remote_wait_minutes": 0,
    },
    "host": {
        # Host reference genomes, sketched with `python -m host_filter build`. Bins are screened
        # against the hosts chosen for each job before the eukaryote check, and contigs that
        # match a host genome are removed as host (euk_qc --host-screen).
        "sketches": {},               # name -> .hsk file, e.g. human = 'D:\\db\\host\\human.hsk'
        "default": [],                # hosts screened in every job, e.g. ["human"]
        "by_habitat": {},             # shortlist habitat -> more hosts, e.g. symbiont_host = ["acropora"]
        "by_job": {},                 # job name (accession or co_<set>) -> more hosts
        "min_containment": 0.3,       # share of a contig's sampled k-mers in one host genome
        "min_hits": 3,
    },
    "place": {
        "refs": "",
        "tool_dir": "",
        "tree": "fasttree",
        "circular_glob": "ns1circ*",  # solver's closed circles: organelle candidates, always placed
        "extra_args": [],
    },
    "ani": {
        # Genome-level novelty check (genome_ani): each checked bin's nuclear contigs against a
        # catalog of published algal genomes, Xu's rule (same species at 95% ANI over 25% of the bin).
        "db": "",                     # database folder from python -m genome_ani catalog / fetch; '' = off
        "tiers": ["HQ", "MQ", "LQ"],  # QC tiers whose bins are compared
        "min_ani": 95.0,
        "min_af": 25.0,               # aligned fraction of the bin, percent
        "extra_args": [],
        # Second opinion from pyskani (alignment-based ANI) on bins flagged ani_near_cutoff, where
        # genome_ani's k-mer ANI can read 1 to 2 points high. Adds ani/skani_check.tsv and one review
        # flag per checked bin (skani_says_new, skani_says_known, skani_agrees or skani_unchecked);
        # it changes no call and no grade. Needs `pip install pyskani` in the place step's Python.
        "skani_check": False,
        "skani_genomes": "",          # folder keeping the genomes it downloads, once each (X:\ani_genomes)
    },
    "report": {
        "novelty_thresholds": "",     # JSON from algae_markers calibrate; '' = algae_markers' own defaults
        "out": "",                    # default <data>/report
        "count_tiers": ["HQ", "MQ"],  # tiers counted as genomes in the headline numbers
        # A marker novelty claim (new species or deeper) counts as a candidate only when genome_ani
        # looked and found no genome of the species (new_species or no_close_genome), and a genome of a
        # relative over a quarter of the bin caps the claim at a new species. false: markers alone.
        "novelty_needs_genome": True,
        # genome_ani two_species_mix (12% or more of the bin closer to a second catalog species):
        # always a review flag; true also grades such an HQ bin MQ (over MIMAG's 10% for HQ)
        "mix_caps_hq": False,
        "after_each_job": True,       # refresh the report with pilot_summary.tsv
        "controls_file": "",          # JSON overriding the positive controls' expected values (controls.py)
    },
    "sightings": {
        # What a job saw but could not finish (sightings.py): parked shards, non-algal or incomplete
        # eukaryotes, organelles without a nuclear bin, bins at their size ceiling.
        "enabled": True,
        "min_shard_mb": 1.0,          # parked shards smaller than this are not listed
        "min_organelle_kb": 15.0,     # unpaired organelles smaller than this are not listed
        "keep_tiers": ["HQ", "MQ"],   # algal bins in these tiers are in scope, not sightings
        "max_fasta_mb": 500.0,        # cap on the parked-shard contigs kept per job (sightings.fa.gz)
    },
    "coassembly": [],                 # [{name = "...", runs = ["SRR...", ...]}]
}


class ConfigError(ValueError):
    pass


def _merge(base: dict, over: dict, where: str = "") -> dict:
    out = copy.deepcopy(base)
    for k, v in over.items():
        if k not in base and where not in ("env", "stage_env", "stage_env.bin", "stage_env.qc",
                                             "stage_env.place", "stage_env.assemble", "stage_env.fetch",
                                             "host.sketches", "host.by_habitat", "host.by_job",
                                             "run.job_cap_gbp"):
            raise ConfigError(f"unknown setting [{where}] {k}" if where else f"unknown section [{k}]")
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            out[k] = _merge(base[k], v, f"{where}.{k}" if where else k)
        else:
            out[k] = v
    return out


@dataclass
class Config:
    raw: dict
    source: Path | None = None
    paths: dict = field(init=False)
    run: dict = field(init=False)

    def __post_init__(self):
        self.paths = self.raw["paths"]
        self.run = self.raw["run"]

    # ---- locations
    def path(self, key: str) -> Path | None:
        v = self.paths.get(key) or ""
        return Path(os.path.expandvars(os.path.expanduser(v))) if v else None

    @property
    def work(self) -> Path:
        return self.path("work")

    @property
    def data(self) -> Path:
        return self.path("data")

    @property
    def sra_cache(self) -> Path:
        return self.path("sra_cache") or self.data / "sra"

    @property
    def state_dir(self) -> Path:
        return self.data / "state"

    @property
    def results_dir(self) -> Path:
        return self.data / "results"

    @property
    def logs_dir(self) -> Path:
        return self.data / "logs"

    @property
    def stop_file(self) -> Path:
        return self.data / self.run["stop_file"]

    # ---- tools and commands
    def tool(self, name: str) -> str:
        v = self.raw["tools"].get(name) or ""
        if name == "python" and not v:
            return sys.executable
        return v

    def tool_values(self) -> dict:
        return {k: self.tool(k) for k in self.raw["tools"]}

    def command(self, name: str, **values) -> list[str]:
        tmpl = self.raw["commands"].get(name) or []
        vals = self.tool_values()
        vals.update({k: str(v) for k, v in values.items()})
        out = []
        for item in tmpl:
            try:
                out.append(str(item).format(**vals))
            except KeyError as exc:
                raise ConfigError(f"commands.{name}: unknown placeholder {exc} in {item!r}") from None
        return out

    def has_command(self, name: str) -> bool:
        return bool(self.raw["commands"].get(name))

    def env_for(self, stage: str) -> dict:
        env = {str(k): str(v) for k, v in self.raw["env"].items()}
        env.update({str(k): str(v) for k, v in self.raw["stage_env"].get(stage, {}).items()})
        extra = []
        if stage == "qc" and self.path("euk_qc_src"):
            extra.append(str(self.path("euk_qc_src")))
        if stage == "qc" and self.path("host_filter_src"):
            extra.append(str(self.path("host_filter_src")))
        if stage == "place" and self.path("markers_src"):
            extra.append(str(self.path("markers_src")))
        if stage == "place" and self.path("genome_ani_src"):
            extra.append(str(self.path("genome_ani_src")))
        if extra:
            prev = env.get("PYTHONPATH") or os.environ.get("PYTHONPATH", "")
            env["PYTHONPATH"] = os.pathsep.join(extra + ([prev] if prev else []))
        return env

    def timeout_s(self, stage: str) -> float | None:
        h = self.raw["timeouts_hours"].get(stage)
        return float(h) * 3600 if h else None


def load_config(path: Path | str) -> Config:
    path = Path(path)
    try:
        with open(path, "rb") as fh:
            user = tomllib.load(fh)
    except tomllib.TOMLDecodeError as exc:
        raise ConfigError(f"{path}: {exc}") from None
    raw = _merge(DEFAULTS, user)
    cfg = Config(raw, path)
    validate(cfg)
    return cfg


def config_from_dict(user: dict) -> Config:
    cfg = Config(_merge(DEFAULTS, user))
    validate(cfg)
    return cfg


def validate(cfg: Config) -> None:
    for key in ("shortlist", "work", "data"):
        if not cfg.paths.get(key):
            raise ConfigError(f"[paths] {key} must be set")
    r = cfg.run
    if float(r["cap_gbp"]) <= 0:
        raise ConfigError("[run] cap_gbp must be positive")
    for key in ("target_cov", "depth_min_gbp"):
        v = r[key]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or v < 0:
            raise ConfigError(f"[run] {key} must be a number, 0 or more")
    if r["target_cov"] and float(r["depth_min_gbp"]) <= 0:
        raise ConfigError("[run] depth_min_gbp must be positive when target_cov is set")
    skip = r["depth_target_skip_slices"]
    if not isinstance(skip, list) or not all(isinstance(x, str) for x in skip):
        raise ConfigError("[run] depth_target_skip_slices must be a list of slice names")
    if not isinstance(r["job_cap_gbp"], dict):
        raise ConfigError("[run.job_cap_gbp] must be a table of job = Gbp")
    for job, v in r["job_cap_gbp"].items():
        if isinstance(v, bool) or not isinstance(v, (int, float)) or v <= 0:
            raise ConfigError(f"[run.job_cap_gbp] {job} must be a positive number of Gbp")
    if r["ram_guard"] and float(r["max_ram_gb"]) > 0:
        if not 0.5 <= float(r["ram_target_fraction"]) <= 1.0:
            raise ConfigError("[run] ram_target_fraction must be from 0.5 to 1")
        if not 0 < float(r["ram_backoff"]) < 1:
            raise ConfigError("[run] ram_backoff must be above 0 and below 1")
        if not 1.0 <= float(r["ram_over_growth"]) <= 2.0:
            raise ConfigError("[run] ram_over_growth must be from 1 to 2")
        if float(r["min_cap_gbp"]) <= 0 or int(r["ram_retries"]) < 0:
            raise ConfigError("[run] min_cap_gbp must be positive and ram_retries 0 or more")
    if not (isinstance(r["adapter_trim"], bool) or r["adapter_trim"] == "auto"):
        raise ConfigError('[run] adapter_trim must be true, false or "auto"')
    if not (isinstance(r["adapter_trim_jobs"], list)
            and all(isinstance(j, str) and j for j in r["adapter_trim_jobs"])):
        raise ConfigError("[run] adapter_trim_jobs must be a list of job names")
    if isinstance(r["adapter_check_pairs"], bool) or not isinstance(r["adapter_check_pairs"], int) \
            or r["adapter_check_pairs"] < 1000:
        raise ConfigError("[run] adapter_check_pairs must be a whole number, 1000 or more")
    if isinstance(r["adapter_trim_min_pct"], bool) or not isinstance(r["adapter_trim_min_pct"], (int, float)) \
            or not 0 <= r["adapter_trim_min_pct"] < 100:
        raise ConfigError("[run] adapter_trim_min_pct must be a number from 0 to below 100")
    if trim_wanted(r) and not cfg.raw["commands"].get("trim"):
        raise ConfigError("[run] adapter_trim or adapter_trim_jobs needs commands.trim")
    if int(r["fetch_ahead"]) < 0:
        raise ConfigError("[run] fetch_ahead must be 0 or more")
    for name, tmpl in cfg.raw["commands"].items():
        if not isinstance(tmpl, list) or not all(isinstance(x, str) for x in tmpl):
            raise ConfigError(f"commands.{name} must be a list of strings (one argument per item)")
    for name in ("prefetch", "fasterq_dump", "probe", "stream", "assemble", "bin"):
        if not cfg.raw["commands"].get(name):
            raise ConfigError(f"commands.{name} must not be empty")
    q = cfg.raw["qc"]
    for k in ("markers_format", "reference_markers_format"):
        if q[k] not in ("busco", "generic"):
            raise ConfigError(f"[qc] {k} must be \"busco\" or \"generic\"")
    if q["remote"]:
        if not q["remote_outbox"] or not q["remote_inbox"]:
            raise ConfigError("[qc] remote = true needs remote_outbox and remote_inbox")
        if isinstance(q["remote_wait_minutes"], bool) or not isinstance(q["remote_wait_minutes"], (int, float)) \
                or q["remote_wait_minutes"] < 0:
            raise ConfigError("[qc] remote_wait_minutes must be a number, 0 or more")
    h = cfg.raw["host"]
    if not isinstance(h["sketches"], dict) or not all(isinstance(v, str) and v for v in h["sketches"].values()):
        raise ConfigError("[host.sketches] must map each host name to a sketch file path")
    named = [("[host] default", h["default"])]
    for table in ("by_habitat", "by_job"):
        if not isinstance(h[table], dict):
            raise ConfigError(f"[host.{table}] must be a table")
        named += [(f"[host.{table}] {k}", v) for k, v in h[table].items()]
    for where, names in named:
        if not isinstance(names, list) or not all(isinstance(x, str) for x in names):
            raise ConfigError(f"{where} must be a list of host names")
        unknown = [x for x in names if x not in h["sketches"]]
        if unknown:
            raise ConfigError(f"{where}: no sketch for host(s) {unknown}; add them to [host.sketches]")
    mc, mh = h["min_containment"], h["min_hits"]
    if isinstance(mc, bool) or not isinstance(mc, (int, float)) or not 0 < mc <= 1:
        raise ConfigError("[host] min_containment must be a number above 0 and at most 1")
    if isinstance(mh, bool) or not isinstance(mh, int) or mh < 1:
        raise ConfigError("[host] min_hits must be a whole number, 1 or more")
    an = cfg.raw["ani"]
    for key, lo, hi in (("min_ani", 50, 100), ("min_af", 0, 100)):
        v = an[key]
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not lo <= v <= hi:
            raise ConfigError(f"[ani] {key} must be a number from {lo} to {hi}")
    if not isinstance(an["tiers"], list) or not an["tiers"] or \
            not all(t in ("HQ", "MQ", "LQ", "unscored") for t in an["tiers"]):
        raise ConfigError("[ani] tiers: a list of HQ, MQ, LQ, unscored")
    if not isinstance(an["extra_args"], list) or not all(isinstance(x, str) for x in an["extra_args"]):
        raise ConfigError("[ani] extra_args must be a list of strings")
    if not isinstance(cfg.raw["report"]["novelty_needs_genome"], bool):
        raise ConfigError("[report] novelty_needs_genome: true or false")
    if not isinstance(cfg.raw["report"]["mix_caps_hq"], bool):
        raise ConfigError("[report] mix_caps_hq: true or false")
    if not isinstance(an["skani_check"], bool):
        raise ConfigError("[ani] skani_check must be true or false")
    if not isinstance(an["skani_genomes"], str):
        raise ConfigError("[ani] skani_genomes must be a folder path")
    if an["skani_check"] and an["db"] and not an["skani_genomes"]:
        raise ConfigError("[ani] skani_check needs skani_genomes: a folder for the reference genomes "
                          "it downloads (on the scratch drive)")
    seen = set()
    for co in cfg.raw["coassembly"]:
        if not isinstance(co, dict) or not co.get("name") or not co.get("runs"):
            raise ConfigError("each [[coassembly]] needs name and runs")
        if co["name"] in seen:
            raise ConfigError(f"coassembly name {co['name']} used twice")
        seen.add(co["name"])


def trim_wanted(run_cfg: dict) -> bool:
    """True when any job may be adapter-trimmed ([run] adapter_trim or adapter_trim_jobs)."""
    return run_cfg.get("adapter_trim") not in (False, None) or bool(run_cfg.get("adapter_trim_jobs"))


def trim_mode(run_cfg: dict, job_name: str):
    """How the fetch step treats one job's reads: False, True (always) or "auto" (check first)."""
    if job_name in (run_cfg.get("adapter_trim_jobs") or []):
        return True
    return run_cfg.get("adapter_trim", False)
