"""Write the first sequence of a gzipped FASTA to another gzipped FASTA (A. thaliana chromosome 1 for tier T9).

    python extract_first_seq.py SRC.fna.gz DST.fna.gz
"""
import gzip
import os
import sys

src, dst = sys.argv[1], sys.argv[2]
n = 0
with gzip.open(src, "rt") as i, gzip.open(dst + ".part", "wt", newline="\n") as o:
    for line in i:
        if line.startswith(">"):
            n += 1
            if n == 2:
                break
            print("first sequence:", line.strip())
        o.write(line)
if n == 0:
    sys.exit(f"no sequence in {src}")
os.replace(dst + ".part", dst)
