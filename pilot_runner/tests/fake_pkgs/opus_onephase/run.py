"""Fake solver: writes two kept bins, one tiny bin and an organelle circle."""
import json, os, sys, time
from pathlib import Path

a = sys.argv[1:]
tier, out = Path(a[a.index("--tier") + 1]), Path(a[a.index("--out") + 1])
state = Path(os.environ["FAKE_STATE"])
# Same lock as fake_tools/fake_tool.py: downloads for the next sample run while
# the solver does, and unlocked appends to the shared call log can tear on Windows.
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
    cnt = state / "solver.count"
    n = int(cnt.read_text()) + 1 if cnt.exists() else 1
    cnt.write_text(str(n))
    with open(state / "calls.jsonl", "a") as fh:
        fh.write(json.dumps({"tool": "solver", "args": a, "n": n}) + "\n")
finally:
    os.close(fd)
    os.unlink(lock)
fails = dict(x.split(":") for x in filter(None, os.environ.get("FAKE_FAIL", "").split(",")))
sleeps = dict(x.split(":") for x in filter(None, os.environ.get("FAKE_SLEEP", "").split(",")))
if "solver" in sleeps:
    time.sleep(float(sleeps["solver"]))
if n <= int(fails.get("solver", 0)):
    sys.exit("solver: injected failure")
assert (tier / "graph.gfa").is_file()
kb = out / "kept_bins"
kb.mkdir(parents=True, exist_ok=True)
(kb / "bin.1.fa").write_text(">c1 depth=40\n" + "ACGT" * 1000 + "\n>c2 depth=41\n" + "GGCC" * 1000 + "\n")
extra = os.environ.get("FAKE_BIN_EXTRA")
if extra:  # real marker sequences for an end-to-end placement check
    with open(kb / "bin.1.fa", "a") as fh:
        fh.write(Path(extra).read_text())
(kb / "bin.2.fa").write_text(">c3 depth=12\n" + "ACGT" * 900 + "\n")
(kb / "bin.3.fa").write_text(">c4\n" + "AC" * 50 + "\n")
if os.environ.get("FAKE_MITO_BIN"):  # a linear organelle bin, too small for the eukaryote check
    (kb / "bin.mito.fa").write_text(">c6 depth=900\n" + "GATC" * 500 + "\n")
(kb / "ns1circ0001.fa").write_text(">c5 circular=true\n" + "ATAT" * 400 + "\n")
# contig <tab> unitig path (id{+|-}:length:depth:flag), as the solver writes it; S = short shared unitig
(out / "contigs.paths.tsv").write_text("".join(f"{c}\t1+:{n}:{d}:*,2-:120:{d * 5}:S\n" for c, n, d in
                                              (("c1", 4000, 40), ("c2", 4000, 41), ("c3", 3600, 12),
                                               ("c5", 1600, 700), ("c6", 2000, 900))))
(out / "unified_manifest.json").write_text("{}")
(out / "unbinned_shards").mkdir(exist_ok=True)
