"""Stand-ins for prefetch, fasterq-dump, fastq-dump, bm-graph, DIAMOND and euk_qc's
scan-rrna / link-rrna.

Behaviour switches (environment):
  FAKE_STATE   folder for call counters and the call log
  FAKE_FAIL    "tool:N,tool:N"  fail the first N calls of a tool
  FAKE_SLEEP   "tool:S"         sleep S seconds before doing anything (to test kills and timeouts)

bm-graph memory behaviour (the runner's memory cap, ramcap.py), all optional:
  FAKE_BM_SOLID        solid k=19 k-mers at 10 Gbp; logged scaled by (bases / 10 Gbp) ** 0.95 (as measured)
  FAKE_BM_HOLD         seconds to wait after that line (the runner may stop it meanwhile)
  FAKE_BM_K19_HOLD     the wait after the k=19 line alone, if not FAKE_BM_HOLD
  FAKE_BM_OVER_ABOVE   Gbp: above this read cap, log a [mem] line at 61 GB, then wait FAKE_BM_HOLD
  FAKE_BM_OOM_ABOVE    Gbp: above this read cap, fail as a failed allocation does
  FAKE_BM_OVERSHOOT_BP bp loaded past --max-bases (the real bm-graph loads a few)
"""
import json
import os
import sys
import time
from pathlib import Path

tool = sys.argv[1]
args = sys.argv[2:]
state = Path(os.environ["FAKE_STATE"])
state.mkdir(parents=True, exist_ok=True)


def setting(name):
    out = {}
    for item in filter(None, os.environ.get(name, "").split(",")):
        k, v = item.split(":")
        out[k] = float(v)
    return out


# Several fake tools run at once (download ahead), and on Windows concurrent appends and
# rewrites can tear, so the counter and the call log are updated under a lock file.
lock = state / "calls.lock"
deadline = time.monotonic() + 30
while True:
    try:
        fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        break
    except (FileExistsError, PermissionError):
        if time.monotonic() > deadline:
            raise
        time.sleep(0.01)
try:
    counter = state / f"{tool}.count"
    n = int(counter.read_text()) + 1 if counter.exists() else 1
    counter.write_text(str(n))
    with open(state / "calls.jsonl", "a") as fh:
        fh.write(json.dumps({"tool": tool, "args": args, "n": n}) + "\n")
finally:
    os.close(fd)
    os.unlink(lock)

if tool in setting("FAKE_SLEEP"):
    time.sleep(setting("FAKE_SLEEP")[tool])
if n <= setting("FAKE_FAIL").get(tool, 0):
    print(f"{tool}: injected failure {n}", file=sys.stderr)
    sys.exit(1)


def opt(name, default=None):
    return args[args.index(name) + 1] if name in args else default


def reads(path, acc, k, n=20, length=150):
    with open(path, "w") as fh:
        for i in range(n):
            fh.write(f"@{acc}.{i} {i}/{k}\n{'ACGT' * (length // 4)}AC\n+\n{'I' * length}\n")


if tool == "prefetch":
    acc, out = args[0], Path(opt("--output-directory"))
    (out / acc).mkdir(parents=True, exist_ok=True)
    single = acc in os.environ.get("FAKE_SINGLE", "").split(",")
    (out / acc / f"{acc}.sra").write_text(f"SRA {acc}{' SINGLE' if single else ''}\n")
elif tool == "fasterq-dump":
    sra, out = Path(args[0]), Path(opt("--outdir"))
    acc = sra.stem
    if "SINGLE" in sra.read_text():
        reads(out / f"{acc}.fastq", acc, 1)
    else:
        reads(out / f"{acc}_1.fastq", acc, 1)
        reads(out / f"{acc}_2.fastq", acc, 2)
        reads(out / f"{acc}.fastq", acc, 0, n=2)   # unpaired leftovers, as --split-3 writes
elif tool == "fastq-dump" and "-Z" in args:      # probe: concatenated spots to stdout
    acc = args[-1]
    for i in range(int(opt("-X"))):
        if "--split-spot" in args:   # mates as separate records sharing the spot name
            for _ in range(2):
                sys.stdout.write(f"@{acc}.{i} {i} length=150\n{'A' * 150}\n+\n{'I' * 150}\n")
        else:
            sys.stdout.write(f"@{acc}.{i} {i} length=300\n{'A' * 300}\n+\n{'I' * 300}\n")
elif tool == "fastq-dump":                       # stream the first N spots
    acc, out = args[-1], Path(opt("--outdir"))
    out.mkdir(parents=True, exist_ok=True)
    reads(out / f"{acc}_1.fastq", acc, 1)
    reads(out / f"{acc}_2.fastq", acc, 2)
elif tool == "fastp":                            # adapter trimming: drop the last 10 bases of each read
    i1, i2, o1, o2 = (Path(opt(x)) for x in ("-i", "-I", "-o", "-O"))
    before = after = nreads = 0
    for src, dst in ((i1, o1), (i2, o2)):
        lines = src.read_text().splitlines()
        with open(dst, "w") as fh:
            for j in range(0, len(lines), 4):
                h, seq, plus, qual = lines[j:j + 4]
                before += len(seq)
                after += len(seq) - 10
                nreads += 1
                fh.write(f"{h}\n{seq[:-10]}\n{plus}\n{qual[:-10]}\n")
    Path(opt("-j")).write_text(json.dumps({
        "summary": {"before_filtering": {"total_reads": nreads, "total_bases": before},
                    "after_filtering": {"total_reads": nreads, "total_bases": after}},
        "adapter_cutting": {"adapter_trimmed_reads": nreads, "adapter_trimmed_bases": before - after}}))
    Path(opt("-h")).write_text("<html></html>")
elif tool == "bm-graph":
    out = Path(opt("--out"))
    for pair in opt("--pairs").split(";"):
        for f in pair.split(","):
            assert Path(f).is_file(), f"missing read file {f}"
    gbp = int(opt("--max-bases", "10000000000")) / 1e9
    hold = float(os.environ.get("FAKE_BM_HOLD", "0"))
    loaded = int(gbp * 1e9) + int(os.environ.get("FAKE_BM_OVERSHOOT_BP", "0"))   # the real one overshoots a little
    print(f"[bm-flowrasm] loaded {int(gbp * 6.6e6)} reads, {loaded} bp, median length 151 (1.0s)",
          file=sys.stderr, flush=True)
    if os.environ.get("FAKE_BM_SOLID"):
        solid = int(float(os.environ["FAKE_BM_SOLID"]) * (gbp / 10) ** 0.95)
        print(f"[table k=19] distinct {int(solid * 1.17)} solid {solid} (min_count 2) [sk_part=1.0s]",
              file=sys.stderr, flush=True)
        time.sleep(float(os.environ.get("FAKE_BM_K19_HOLD", hold)))
    if gbp > float(os.environ.get("FAKE_BM_OOM_ABOVE", "1e9")):
        print("memory allocation of 1073741824 bytes failed", file=sys.stderr, flush=True)
        sys.exit(3)
    if gbp > float(os.environ.get("FAKE_BM_OVER_ABOVE", "1e9")):
        print("[mem] k=21 table+unitigs peak 53.59 GB | now rss 43.04 footprint 44.16 | max footprint 61.17 GB",
              file=sys.stderr, flush=True)
        time.sleep(hold)
    out.mkdir(parents=True, exist_ok=True)
    (out / "graph.gfa").write_text("S\t1\tACGT\n")
    (out / "unitig_graph.gfa").write_text("S\t1\tACGT\n")
    (out / "unitig_prof.tsv").write_text("1\t10\n")
elif tool == "diamond":
    q, out = Path(opt("-q")), Path(opt("-o"))
    names = [l[1:].split()[0] for l in q.read_text().splitlines() if l.startswith(">")]
    out.write_text("".join(f"{c}\tsubj\t90\t100\t1\t300\t1e-30\t200\t3055\n" for c in names))
elif tool == "scan-rrna":
    assert Path(opt("--bins")).is_dir()
    out = Path(opt("--out"))
    out.mkdir(parents=True, exist_ok=True)
    (out / "rrna.tsv").write_text("contig\ttype\tcounted\n")
elif tool == "link-rrna":
    assert (Path(opt("--graph")) / "unitig_graph.gfa").is_file()
    assert Path(opt("--paths")).is_file()
    out = Path(opt("--out"))
    out.mkdir(parents=True, exist_ok=True)
    (out / "rrna_links.tsv").write_text("component\tbin\tstatus\n")
else:
    sys.exit(f"unknown fake tool {tool}")
