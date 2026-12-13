# Per-run algal summary for the host pool. Writes /tmp/work/runtax2.parquet
import pandas as pd, numpy as np, glob, sys
tx=pd.read_parquet('/tmp/work/taxonomy.parquet',columns=['tax_id','parent_id','rank','sci_name']).drop_duplicates('tax_id').set_index('tax_id')
par=tx.parent_id.to_dict(); rk=tx['rank'].to_dict(); nm=tx.sci_name.to_dict()
CHARO={'Zygnematophyceae','Klebsormidiophyceae','Charophyceae','Coleochaetophyceae','Mesostigmatophyceae','Chlorokybophyceae'}
def lineage(t):
    out={}
    while t in par and t!=1 and len(out)<40:
        r=rk.get(t)
        if r in('phylum','class','family','genus','clade') and r not in out: out[r]=nm[t]
        if nm.get(t)=='Symbiodiniaceae': out['sym']=1
        if nm.get(t) in CHARO: out['class']=nm[t]
        t=par[t]
    return out
d=pd.concat([pd.read_parquet(f) for f in sorted(glob.glob('/tmp/work/tax2/*.parquet'))])
d=d.groupby(['acc','tax_id','rank'],as_index=False).total_count.max()
info=pd.read_parquet('/tmp/work/info2.parquet').set_index('acc')
CTX={2:'bact',2157:'arch',10239:'vir',2759:'euk',33208:'metazoa',4751:'fungi',3193:'embryo',9606:'human',1117:'cyano',6073:'cnidaria',6040:'porifera',147547:'lecanoro',7711:'chordata',6656:'arthropoda',6447:'mollusca',5878:'ciliophora',29178:'foram',35493:'streptophyta',33090:'viridiplantae',252141:'symbiodin',2836:'diatoms'}
TOP=[3041,2763,2696291,2830,2864,3027,38254,29197,2704141,2806169,131209,131220,131213,96475,304574,304573]
c=d[d.tax_id.isin(list(CTX))].pivot_table(index='acc',columns='tax_id',values='total_count',aggfunc='max').rename(columns=CTX)
alg=d[d.tax_id.isin(TOP)].groupby('acc').total_count.sum().rename('alg')
g=d[d['rank']=='genus'].copy()
gl={t:lineage(t) for t in g.tax_id.unique()}
g['genus']=g.tax_id.map(nm); g['cls']=g.tax_id.map(lambda t: gl[t].get('class') or gl[t].get('phylum') or '?')
g['phy']=g.tax_id.map(lambda t: gl[t].get('phylum','?')); g['sym']=g.tax_id.map(lambda t:'sym' in gl[t])
g=g.sort_values('total_count',ascending=False)
gsum=g.groupby('acc').total_count.sum().rename('gsum')
top=g.groupby('acc').head(2)
t1=top.groupby('acc').nth(0).set_index('acc')[['genus','cls','phy','sym','total_count']].rename(columns={'total_count':'g1'})
t2=top.groupby('acc').nth(1).set_index('acc')[['genus','total_count']].rename(columns={'genus':'genus2','total_count':'g2'})
sp=d[d['rank']=='species'].sort_values('total_count',ascending=False).groupby('acc').head(1).set_index('acc')
sp=sp.assign(species=sp.tax_id.map(nm))[['species','total_count']].rename(columns={'total_count':'s1'})
R=c.join(alg,how='outer').join(gsum).join(t1).join(t2).join(sp).join(info)
R=R.fillna({k:0 for k in ['alg','gsum','g1','g2','s1']+list(CTX.values())})
R.to_parquet('/tmp/work/runtax2.parquet'); print(len(R), (R.alg>0).sum(), (R.alg>=2000).sum())
