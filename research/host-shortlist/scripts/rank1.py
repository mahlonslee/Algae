# Join pool metadata with STAT summary; host lineage; coverage rule. Writes /tmp/work/joined2.parquet
import pandas as pd, numpy as np, sys
sys.path.insert(0,'/tmp/work'); from gsize import GENUS, CLASS
R=pd.read_parquet('/tmp/work/runtax2.parquet'); R=R[R.alg>=200]
P=pd.read_parquet('/tmp/work/pool2.parquet').drop_duplicates('acc').set_index('acc')
X=P.join(R,how='inner')
# host lineage from the organism name (HOSTGEN) via NCBI taxonomy
tx=pd.read_parquet('/tmp/work/taxonomy.parquet',columns=['tax_id','parent_id','rank','sci_name'])
byname=tx.drop_duplicates('sci_name').set_index('sci_name').tax_id.to_dict()
t2=tx.drop_duplicates('tax_id').set_index('tax_id'); par=t2.parent_id.to_dict(); nm=t2.sci_name.to_dict(); rk=t2['rank'].to_dict()
def lin(o):
    t=byname.get(o); out=[]
    while t and t in par and t!=1 and len(out)<60: out.append(nm[t]); t=par[t]
    return out
GROUPS=[('lichen_fungus',{'Lecanoromycetes','Lichinomycetes','Arthoniomycetes','Verrucariales','Pyrenulales','Coniocybomycetes','Collemataceae','Peltigerales'}),
        ('cnidarian',{'Cnidaria'}),('sponge',{'Porifera'}),('mollusc',{'Mollusca'}),('ciliate',{'Ciliophora'}),
        ('foram_radiolarian',{'Foraminifera','Radiolaria','Retaria'}),('acoel_flatworm',{'Xenacoelomorpha','Platyhelminthes'}),
        ('ascidian',{'Ascidiacea','Tunicata'}),('amphibian',{'Amphibia'}),('echinoderm',{'Echinodermata'}),
        ('crustacean_rotifer',{'Crustacea','Rotifera','Branchiopoda'}),('other_aquatic_animal',{'Annelida','Bryozoa','Nematoda','Actinopterygii','Brachiopoda','Hemichordata','Placozoa','Ctenophora','Nemertea','Tardigrada'}),
        ('bryophyte',{'Bryophyta','Marchantiophyta','Anthocerotophyta'}),('fern',{'Polypodiopsida'}),
        ('aquatic_plant',{'Lemnoideae','Nymphaeales','Ceratophyllales','Haloragaceae','Hydrocharitaceae','Zosteraceae','Posidoniaceae','Cymodoceaceae'}),
        ('land_plant',{'Embryophyta'}),('insect',{'Insecta'}),('fungus',{'Fungi'}),('other_protist',{'Eukaryota'})]
def grp(o,pool):
    if pool=='HOSTMG':
        o=o.lower()
        for k,w in [('coral_reef_water','coral reef'),('lichen_fungus','lichen'),('cnidarian','coral'),('sponge','sponge'),('ascidian','ascidian'),('ascidian','tunicate'),('aquatic_plant','seagrass'),('aquatic_plant','duckweed'),('aquatic_plant','aquatic plant'),('bryophyte','moss'),('bryophyte','bryophyte'),('cnidarian','anemone'),('cnidarian','jellyfish'),('cnidarian','hydrozoan'),('mollusc','mollusc'),('foram_radiolarian','foraminifera'),('ciliate','ciliate'),('amphibian','salamander'),('fern','fern'),('land_plant','plant'),('land_plant','phyllosphere')]:
            if w in o: return k
        return 'host_metagenome_other'
    L=set(lin(o))
    for k,s in GROUPS:
        if L&s: return k
    return 'unknown'
og={(o,p):grp(o,p) for o,p in X[['organism','pool']].drop_duplicates().itertuples(index=False)}
X['host_group']=[og[(o,p)] for o,p in zip(X.organism,X.pool)]
X['spots']=X.analyzed_spot_count.replace(0,np.nan)
for k in ['alg','euk','metazoa','embryo','fungi','bact','symbiodin','lecanoro']:
    X[k+'_share']=X[k]/X.spots
X['dom']=np.where(X.gsum>0,X.g1/X.gsum,0)
X['host_share']=(X.metazoa+X.embryo+X.fungi)/X.spots
def gs(r):
    if r.sym: return CLASS['Symbiodiniaceae']
    return GENUS.get(r.genus) or CLASS.get(r.cls) or 100
X['gsize_mb']=[gs(r) for r in X[['genus','cls','sym']].itertuples()]
X['use_mbp']=X.mbases.clip(upper=10000)
X['dom_share']=X.alg_share*X.dom
X['cov10']=X.use_mbp*X.dom_share/X.gsize_mb
X.to_parquet('/tmp/work/joined2.parquet')
print(len(X)); print(X.groupby('host_group').agg(n=('alg','size'),cov5=('cov10',lambda s:(s>=5).sum()),cov20=('cov10',lambda s:(s>=20).sum())).to_string())
