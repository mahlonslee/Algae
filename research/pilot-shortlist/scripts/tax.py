import sys;sys.path.insert(0,'/tmp/work')
from rfile import listkeys
import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc, subprocess, os, pandas as pd
from concurrent.futures import ProcessPoolExecutor
B="https://sra-pub-metadata-us-east-1.s3.amazonaws.com/"
tx=pd.read_parquet('/tmp/work/taxonomy.parquet')
R=[(424756,427084),(491239,491269),(427084,427123),(490929,491239),(491736,494663),(496931,496955),(494678,494817),(496705,496908),(497202,497233),(495153,495238),(499363,502596),(503990,505084)]
m=False
for a,b in R: m=m|((tx.ileft>=a)&(tx.ileft<b))
alg=tx[m & tx['rank'].isin(['phylum','class','order','family','genus','species','clade','subphylum','superclass'])].tax_id.astype('int32').unique()
ctx=[2,2157,10239,2759,33208,4751,3193,9606,1117,6073,6040,147547,7711,6656,35493,3041,2836,2830,2864,3027,2763,2696291,2870]
ALG=pa.array(alg,pa.int32()); CTX=pa.array(ctx,pa.int32())
pool=pd.read_parquet('/tmp/work/pool.parquet',columns=['acc','librarysource'])
POOL=pa.array(pool[pool.librarysource!='METATRANSCRIPTOMIC'].acc.unique())
def do(ik):
    i,k=ik; out=f'/tmp/work/tax/{i}.parquet'
    if os.path.exists(out): return
    f=f'/tmp/work/tx{i}.parquet'
    subprocess.run(['curl','-s','--retry','8','-o',f,B+k],check=True)
    pf=pq.ParquetFile(f); parts=[]
    for g in range(pf.num_row_groups):
        t=pf.read_row_group(g,columns=['acc','tax_id','rank','total_count'])
        mk=pc.or_(pc.is_in(t['tax_id'],CTX), pc.and_(pc.is_in(t['tax_id'],ALG),pc.greater_equal(t['total_count'],200)))
        t=t.filter(mk); t=t.filter(pc.is_in(t['acc'],POOL)); parts.append(t)
    pq.write_table(pa.concat_tables(parts),out); os.remove(f); print(i,flush=True)
if __name__=='__main__':
    os.makedirs('/tmp/work/tax',exist_ok=True)
    ks=listkeys('sra_tax_analysis_tool/tax_analysis/')
    with ProcessPoolExecutor(4) as ex: list(ex.map(do,enumerate(ks)))
    print('DONE')
