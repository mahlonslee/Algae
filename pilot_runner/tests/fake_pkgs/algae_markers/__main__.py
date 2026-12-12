"""Fake algae_markers: one row per input bin."""
import sys
from pathlib import Path

a = sys.argv[1:]
if a[0] == "--tool-dir":
    a = a[2:]
assert a[0] == "run"
inp, out = Path(a[1]), Path(a[a.index("--out") + 1])
assert Path(a[a.index("--refs") + 1]).is_dir()
out.mkdir(parents=True, exist_ok=True)
rows = ["bin\tn_18S\tn_16S_plastid\tn_rbcL"]
for f in sorted(inp.iterdir()):
    rows.append(f"{f.stem}\t1\t0\t0")
(out / "bins.tsv").write_text("\n".join(rows) + "\n")
