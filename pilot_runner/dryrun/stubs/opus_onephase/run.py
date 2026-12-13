"""Stand-in for the solver (opus_onephase.run) in the dry run.

Checks the graph folder from the assembler stand-in, then writes kept_bins/ with the
fixture genomes in DRYRUN_GENOMES: an algal bin, a bacterial bin, a fragment below the
eukaryote-check size and an organelle circle, as the real solver would name them.

DRYRUN_SLOW="bin:SECONDS" makes it sleep first, writing a partial bin straight away so a
kill leaves half-written output behind (which the runner must never keep).
"""
import argparse
import os
import shutil
import sys
import time
from pathlib import Path

ap = argparse.ArgumentParser()
ap.add_argument("--tier", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--no-uemb", action="store_true")
ap.add_argument("--algae", action="store_true")
a = ap.parse_args()

if not (Path(a.tier) / "graph.gfa").is_file():
    sys.exit(f"no graph.gfa in {a.tier}")
if not a.algae:
    sys.exit("expected --algae")
genomes = Path(os.environ["DRYRUN_GENOMES"])
out = Path(a.out)
kb = out / "kept_bins"
kb.mkdir(parents=True, exist_ok=True)
slow = dict(x.split(":") for x in filter(None, os.environ.get("DRYRUN_SLOW", "").split(",")))
if "bin" in slow:
    (kb / "bin.1.fa").write_text(">half_written\nACGT\n")
    time.sleep(float(slow["bin"]))
for src, dst in (("alga.fa", "bin.1.fa"), ("bacterium.fa", "bin.2.fa"), ("tiny.fa", "bin.3.fa"),
                 ("plastid.fa", "ns1circ0001.fa")):
    shutil.copyfile(genomes / src, kb / dst)
(out / "unified_manifest.json").write_text('{"bins": 4}\n')
print("solver (stand-in): 4 bins")
