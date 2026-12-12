import sys;sys.path.insert(0,'/tmp/work')
from rfile import listkeys
import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc, subprocess, os
from concurrent.futures import ThreadPoolExecutor
B="https://sra-pub-metadata-us-east-1.s3.amazonaws.com/"
cols=['acc','assay_type','librarysource','libraryselection','librarylayout','platform','instrument','organism','bioproject','sra_study','biosample','mbases','avgspotlen','releasedate','geo_loc_name_country_calc','collection_date_sam','geo_loc_name_sam','sample_name','center_name']
def do(i_k):
    i,k=i_k; f=f'/tmp/work/m{i}.parquet'; out=f'/tmp/work/meta/{i}.parquet'
    if os.path.exists(out): return
    subprocess.run(['curl','-s','--retry','5','-o',f,B+k],check=True)
    t=pq.read_table(f,columns=cols)
    m=pc.and_(pc.equal(t['assay_type'],'WGS'), pc.is_in(t['librarysource'],pa.array(['METAGENOMIC','GENOMIC','METATRANSCRIPTOMIC'])))
    m=pc.and_(m,pc.greater_equal(pc.fill_null(t['mbases'],0),300))
    pq.write_table(t.filter(m),out); os.remove(f); print(i,t.num_rows,flush=True)
os.makedirs('/tmp/work/meta',exist_ok=True)
ks=listkeys('sra/metadata/')
with ThreadPoolExecutor(5) as ex: list(ex.map(do,enumerate(ks)))
