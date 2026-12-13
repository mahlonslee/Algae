# Second-wave pool: "host genome" uploads (GENOMIC WGS of a non-algal eukaryote)
# plus host-associated metagenomes (coral, sponge, lichen ...). Writes /tmp/work/meta2/*.parquet
import sys;sys.path.insert(0,'/tmp/work')
from rfile import listkeys
import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc, subprocess, os, pandas as pd
from concurrent.futures import ThreadPoolExecutor
B="https://sra-pub-metadata-us-east-1.s3.amazonaws.com/"
cols=['acc','assay_type','librarysource','librarylayout','platform','instrument','organism','bioproject','sra_study','biosample','mbases','releasedate','geo_loc_name_country_calc','library_name','center_name','jattr']
tx=pd.read_parquet('/tmp/work/taxonomy.parquet',columns=['tax_id','sci_name','ileft','rank'])
T=pd.read_parquet('/tmp/work/taxonomy.parquet',columns=['tax_id','ileft','iright']).set_index('tax_id')
def inside(ids):
    m=False
    for t in ids:
        a,b=T.loc[t,'ileft'],T.loc[t,'iright']; m=m|((tx.ileft>=a)&(tx.ileft<b))
    return m
EUK=[2759]
ALGAE=[3041,2763,2696291,2830,2864,3027,38254,29197,2704141,2806169,131209,131220,  # chlorophytes, reds, glauco, haptos, dinos, crypto...
       131213,96475,304574,304573]  # charophyte algal classes (Chlorokybo-, Mesostigmato-, Zygnemato-, Charo-, Coleochaeto-)
DROP=[40674,8782,32561]  # Mammalia, Aves, Sauria (terrestrial; no photosymbionts)
keep=inside(EUK)&~inside(ALGAE)&~inside(DROP)
NAMES=pa.array(tx[keep].sci_name.unique())
HOSTMG=pa.array(['coral metagenome','sponge metagenome','lichen metagenome','seagrass metagenome','marine plant metagenome','ascidian metagenome','invertebrate metagenome','mollusc metagenome','coral reef metagenome','symbiont metagenome','plant metagenome','moss metagenome','bryophyte metagenome','phyllosphere metagenome','epibiont metagenome','foraminifera metagenome','ciliate metagenome','protist metagenome','eukaryotic metagenome','hydrozoan metagenome','jellyfish metagenome','sea anemone metagenome','tunicate metagenome','salamander metagenome','fern metagenome','duckweed metagenome','aquatic plant metagenome','macroalgae metagenome','seaweed metagenome','alga metagenome','algae metagenome'])
SR=pa.array(['ILLUMINA','DNBSEQ','BGISEQ','ELEMENT'])
def do(i_k):
    i,k=i_k; f=f'/tmp/work/m{i}.parquet'; out=f'/tmp/work/meta2/{i}.parquet'
    if os.path.exists(out): return
    subprocess.run(['curl','-s','--retry','5','-o',f,B+k],check=True)
    t=pq.read_table(f,columns=cols)
    base=pc.and_(pc.and_(pc.equal(t['assay_type'],'WGS'),pc.is_in(t['platform'],SR)),pc.greater_equal(pc.fill_null(t['mbases'],0),300))
    hg=pc.and_(pc.equal(t['librarysource'],'GENOMIC'),pc.is_in(t['organism'],NAMES))
    hm=pc.and_(pc.equal(t['librarysource'],'METAGENOMIC'),pc.is_in(t['organism'],HOSTMG))
    t=t.filter(pc.and_(base,pc.or_(hg,hm)))
    t=t.append_column('pool',pc.if_else(pc.equal(t['librarysource'],'GENOMIC'),'HOSTGEN','HOSTMG'))
    pq.write_table(t,out); os.remove(f); print(i,t.num_rows,flush=True)
os.makedirs('/tmp/work/meta2',exist_ok=True)
ks=listkeys('sra/metadata/')
with ThreadPoolExecutor(5) as ex: list(ex.map(do,enumerate(ks)))
import glob
d=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob('/tmp/work/meta2/*.parquet'))]).drop_duplicates('acc')
d.to_parquet('/tmp/work/pool2.parquet'); print(len(d), d.pool.value_counts().to_dict())
