"""Offline stand-ins for prefetch and fastq-dump, for machines that cannot reach NCBI.

Only used when the dry run is given --mirror. The real sra-tools resolve an accession
through NCBI's locator, which the cloud build machine cannot reach, so:

  prefetch ACC --output-directory DIR ...   copies MIRROR/ACC.sra to DIR/ACC/ACC.sra, as
                                            prefetch lays it out
  fastq-dump ... ACC                        runs the REAL fastq-dump with ACC replaced by
                                            the path of MIRROR/ACC.sra

fasterq-dump is always the real program. MIRROR/ACC.sra may be a copy of any real run.
DRYRUN_NET_FAIL=<file>: the first prefetch fails as if the connection dropped, once.
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

tool, args = sys.argv[1], sys.argv[2:]
mirror = Path(os.environ["DRYRUN_MIRROR"])
real_bin = os.environ.get("DRYRUN_SRA_BIN", "")

if tool == "prefetch":
    acc = args[0]
    out = Path(args[args.index("--output-directory") + 1])
    flag = os.environ.get("DRYRUN_NET_FAIL")
    if flag and not Path(flag).exists():
        Path(flag).write_text("dropped once\n")
        sys.exit("prefetch (mirror): connection reset by peer")
    src = mirror / f"{acc}.sra"
    if not src.is_file():
        sys.exit(f"prefetch (mirror): {acc} not found")
    (out / acc).mkdir(parents=True, exist_ok=True)
    tmp = out / acc / f"{acc}.sra.tmp"
    shutil.copyfile(src, tmp)
    os.replace(tmp, out / acc / f"{acc}.sra")
    print(f"'{acc}' was downloaded successfully")
elif tool == "fastq-dump":
    acc = args[-1]
    exe = os.path.join(real_bin, "fastq-dump") if real_bin else "fastq-dump"
    sys.exit(subprocess.call([exe] + args[:-1] + [str(mirror / f"{acc}.sra")]))
else:
    sys.exit(f"unknown tool {tool}")
