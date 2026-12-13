# Stream every NCBI STAT tax_analysis file and keep, for pool runs only: context clades,
# and algal taxa (any rank) with >=200 reads. Writes /tmp/work/tax2/*.parquet
import sys;sys.path.insert(0,'/tmp/work')
from rfile import listkeys
import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc, subprocess, os, pandas as pd
from concurrent.futures import ProcessPoolExecutor
B="https://sra-pub-metadata-us-east-1.s3.amazonaws.com/"
tx=pd.read_parquet('/tmp/work/taxonomy.parquet',columns=['tax_id','rank','ileft','iright'])
T=tx.set_index('tax_id')
ALGAE=[3041,2763,2696291,2830,2864,3027,38254,29197,2704141,2806169,131209,131220,131213,96475,304574,304573]
m=False
for t in ALGAE: m=m|((tx.ileft>=T.loc[t,'ileft'])&(tx.ileft<T.loc[t,'iright']))
alg=tx[m & tx['rank'].isin(['phylum','class','order','family','genus','species','clade','subphylum','superclass'])].tax_id.astype('int32').unique()
# context: bacteria, archaea, viruses, eukaryota, metazoa, fungi, embryophyta, human, cyanobacteria, cnidaria, porifera,
# lecanoromycetes, chordata, arthropoda, mollusca, ciliophora, foraminifera, streptophyta, viridiplantae, symbiodiniaceae, bacillariophyta
ctx=[2,2157,10239,2759,33208,4751,3193,9606,1117,6073,6040,147547,7711,6656,6447,5878,29178,35493,33090,252141,2836]
ALG=pa.array(alg,pa.int32()); CTX=pa.array(ctx,pa.int32())
POOL=pa.array(pd.read_parquet('/tmp/work/pool2.parquet',columns=['acc']).acc.unique())
def do(ik):
    i,k=ik; out=f'/tmp/work/tax2/{i}.parquet'
    if os.path.exists(out): return
    f=f'/tmp/work/tx{i}.parquet'
    subprocess.run(['curl','-s','--retry','8','-o',f,B+k],check=True)
    pf=pq.ParquetFile(f); parts=[]
    for g in range(pf.num_row_groups):
        t=pf.read_row_group(g,columns=['acc','tax_id','rank','total_count'])
        t=t.filter(pc.is_in(t['acc'],POOL))
        mk=pc.or_(pc.is_in(t['tax_id'],CTX), pc.and_(pc.is_in(t['tax_id'],ALG),pc.greater_equal(t['total_count'],200)))
        parts.append(t.filter(mk))
    pq.write_table(pa.concat_tables(parts),out); os.remove(f); print(i,flush=True)
if __name__=='__main__':
    os.makedirs('/tmp/work/tax2',exist_ok=True)
    ks=listkeys('sra_tax_analysis_tool/tax_analysis/')
    with ProcessPoolExecutor(4) as ex: list(ex.map(do,enumerate(ks)))
    print('DONE')
