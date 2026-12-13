# NCBI taxonomy snapshot used by STAT. Writes /tmp/work/taxonomy.parquet
import sys;sys.path.insert(0,'/tmp/work')
from rfile import listkeys
import pyarrow.parquet as pq, pyarrow as pa, subprocess, os
B="https://sra-pub-metadata-us-east-1.s3.amazonaws.com/"
os.makedirs('/tmp/work/txraw',exist_ok=True); ts=[]
for i,k in enumerate(listkeys('sra_tax_analysis_tool/taxonomy/')):
    f=f'/tmp/work/txraw/{i}.parquet'   # named .gz upstream but plain parquet
    subprocess.run(['curl','-s','--retry','5','-o',f,B+k],check=True); ts.append(pq.read_table(f))
pq.write_table(pa.concat_tables(ts),'/tmp/work/taxonomy.parquet'); print(sum(t.num_rows for t in ts))
