# STAT run summary (analysed spot counts) for pool runs. Writes /tmp/work/info2.parquet
import sys;sys.path.insert(0,'/tmp/work')
from rfile import listkeys
import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc, subprocess, os, pandas as pd
from concurrent.futures import ThreadPoolExecutor
B="https://sra-pub-metadata-us-east-1.s3.amazonaws.com/"
POOL=pa.array(pd.read_parquet('/tmp/work/pool2.parquet',columns=['acc']).acc.unique())
def do(ik):
    i,k=ik; f=f'/tmp/work/inf{i}.parquet'
    subprocess.run(['curl','-s','--retry','8','-o',f,B+k],check=True)
    t=pq.read_table(f,columns=['acc','analyzed_spot_count','total_spot_count']); os.remove(f)
    return t.filter(pc.is_in(t['acc'],POOL))
ks=listkeys('sra_tax_analysis_tool/tax_analysis_info/')
with ThreadPoolExecutor(3) as ex: ts=list(ex.map(do,enumerate(ks)))
t=pa.concat_tables(ts).to_pandas().drop_duplicates('acc')
t.to_parquet('/tmp/work/info2.parquet'); print(len(t))
