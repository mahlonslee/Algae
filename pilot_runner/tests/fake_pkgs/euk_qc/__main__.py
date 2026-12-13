"""Fake euk_qc: grades bin.1 HQ, everything else rejected, and checks its inputs exist."""
import sys
from pathlib import Path

a = sys.argv[1:]
assert a[0] == "run"
bins, out = Path(a[a.index("--bins") + 1]), Path(a[a.index("--out") + 1])
for flag in ("--diamond", "--taxdump", "--tiara", "--host-screen"):
    if flag in a:
        assert Path(a[a.index(flag) + 1]).exists(), flag
out.mkdir(parents=True, exist_ok=True)
rows = ["bin\ttier\tcompleteness"]
for f in sorted(bins.iterdir()):
    name = f.name.rsplit(".fa", 1)[0]
    rows.append(f"{name}\t{'HQ' if name == 'bin.1' else 'rejected'}\t95.0")
(out / "summary.tsv").write_text("\n".join(rows) + "\n")
