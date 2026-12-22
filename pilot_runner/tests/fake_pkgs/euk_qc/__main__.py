"""Fake euk_qc: grades bin.1 HQ, everything else rejected, and checks its inputs exist.
`organelles` calls every circle a plastid paired with bin.1, every other file a prokaryote,
except files whose name contains "mito", which are unpaired mitochondria."""
import sys
from pathlib import Path

a = sys.argv[1:]
if a[0] == "scan-markers":                  # a marker table folder, named by its lineage sets
    out = Path(a[a.index("--out") + 1])
    out.mkdir(parents=True, exist_ok=True)
    sets = a[a.index("--lineage") + 1:]
    (out / "lineages.tsv").write_text("".join(f"{Path(s).name}\n" for s in sets))
    sys.exit(0)
assert a[0] in ("run", "organelles")
for flag in ("--diamond", "--taxdump", "--tiara", "--host-screen", "--bins-summary", "--depth", "--rrna", "--rrna-links"):
    if flag in a:
        assert Path(a[a.index(flag) + 1]).exists(), flag
out = Path(a[a.index("--out") + 1])
out.mkdir(parents=True, exist_ok=True)
(out / "argv.txt").write_text("\n".join(a) + "\n")
if a[0] == "run":
    import json
    (out / "argv.json").write_text(json.dumps(a))
    bins = Path(a[a.index("--bins") + 1])
    rows = ["bin\ttier\tcompleteness"]
    for f in sorted(bins.iterdir()):
        name = f.name.rsplit(".fa", 1)[0]
        rows.append(f"{name}\t{'HQ' if name == 'bin.1' else 'rejected'}\t95.0")
    (out / "summary.tsv").write_text("\n".join(rows) + "\n")
else:
    import fnmatch
    seqs = Path(a[a.index("--seqs") + 1])
    glob = a[a.index("--circular-glob") + 1]
    rows = ["file\tkind\tcategory\tbp\tcircular\tpaired_bin\tpair_basis"]
    for f in sorted(seqs.iterdir()):
        name = f.name.rsplit(".fa", 1)[0]
        bp = sum(len(l.strip()) for l in f.read_text().splitlines() if not l.startswith(">"))
        if fnmatch.fnmatch(name, glob):
            paired = "bin.1" if "--bins-summary" in a else ""
            rows.append(f"{name}\tcircle\tplastid\t{bp}\tTrue\t{paired}\tlineage agrees to class")
        elif "mito" in name:
            rows.append(f"{name}\tfragment\tmitochondrion\t{bp}\tFalse\t\tlineage matches no nuclear bin")
        else:
            rows.append(f"{name}\tfragment\tprokaryote\t{bp}\tFalse\t\t")
    (out / "organelles.tsv").write_text("\n".join(rows) + "\n")
    (out / "paired.tsv").write_text("bin\tpaired_plastid_bp\n")
