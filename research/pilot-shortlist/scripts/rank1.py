import pandas as pd, numpy as np, re, sys
sys.path.insert(0,'/tmp/work'); from gsize import GENUS, CLASS
R=pd.read_parquet('/tmp/work/runtax.parquet')
P=pd.read_parquet('/tmp/work/pool.parquet').drop_duplicates('acc').set_index('acc')
P=P[P.librarysource!='METATRANSCRIPTOMIC']
# fix lichen false positive
P=P[~((P.pool=='HOSTGEN')&P.organism.str.contains('licheniformis',na=False))]
X=P.join(R,how='inner')
X['spots']=X.analyzed_spot_count.replace(0,np.nan)
X['alg_share']=X.alg/X.spots
X['dom']=np.where(X.gsum>0,X.g1/X.gsum,0)
X['host_share']=(X.metazoa+X.embryo)/X.spots
X['euk_share']=X.euk/X.spots
X['bact_share']=X.bact/X.spots
def gs(r):
    if r.sym: return CLASS['Symbiodiniaceae']
    return GENUS.get(r.genus) or CLASS.get(r.cls) or 100
X['gsize_mb']=[gs(r) for r in X[['genus','cls','sym']].itertuples()]
X['use_mbp']=X.mbases.clip(upper=10000)
# dominant alga share ~ algal share * genus dominance (STAT genus share of algal reads)
X['dom_share']=X.alg_share*X.dom
X['cov10']=X.use_mbp*X.dom_share/X.gsize_mb
X.to_parquet('/tmp/work/joined.parquet')
c=X[(X.cov10>=20)]
print(len(X),len(c)); print(c.pool.value_counts())
print(c.cls.value_counts().head(25))
print(c.organism.value_counts().head(40))
