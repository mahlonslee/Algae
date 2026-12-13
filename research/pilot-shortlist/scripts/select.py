import pandas as pd, numpy as np, re
X=pd.read_parquet('/tmp/work/joined.parquet')
A=pd.read_parquet('/tmp/work/attrtext.parquet')
X=X.join(A,how='left'); X['text']=X.text.fillna('')
T=(X.organism.fillna('')+' ; '+X.text+' ; '+X.library_name.fillna('')).str.lower()
H=[('snow_ice',r'snow|glacier|cryoconite|sea[ -]ice|ice core|first year ice|multi-?year ice|under ice|ice metagenome|permafrost'),
   ('lichen',r'lichen'),('biocrust',r'biocrust|soil crust|biological soil|moss crust|lichen crust|cryptogam|hypolith'),
   ('symbiont_host',r'coral|sponge|porifera|cnidari|anemone|acropora|pocillopora|stylophora|tridacna|elysia|paramecium bursaria|hydra|ambystoma|ascidian|symbio|foraminifer|radiolar'),
   ('acid_hot',r'hot ?spring|hotspring|acidic|acid mine|acid spring|geotherm|mine drainage|volcan|fumarol|solfatar'),
   ('hypersaline',r'hypersaline|saltern|salt pond|brine|solar salt|salt lake|halite|crystallizer'),
   ('bloom',r'bloom|red tide|harmful alga|\bhab\b|scum'),
   ('pond_wastewater',r'raceway|wastewater|waste water|sewage|lagoon|photobioreactor|algae cultivation|algal cultivation|stabilization pond|oxidation pond|high rate|\bpond'),
   ('polar_marine',r'arctic|antarctic|polar|southern ocean|greenland|svalbard'),
   ('marine_plankton',r'marine|seawater|sea water|ocean|plankton|coastal|estuar|\bbay\b|lagoon|salt marsh'),
   ('freshwater',r'lake|river|freshwater|reservoir|stream|riverine|creek|pond'),
   ('soil_sediment',r'soil|sediment|mud|peat'),]
def hab(t):
    for k,p in H:
        if re.search(p,t): return k
    return 'other'
X['habitat']=[hab(t) for t in T]
# virus stocks grown on lab algal cultures (e.g. PBCV-1 on Chlorella) are not field hosts
labvir=X.organism.fillna('').str.contains(r'virus|phage',case=False)
X.loc[labvir,'habitat']='lab_culture'
# culture / phycosphere of a named alga = positive control, not discovery
X['culture']=T.str.contains(r'host=(?:phaeodactylum|chlorella|chlamydomonas|nannochloropsis|thalassiosira|emiliania|tetraselmis|dunaliella|haematococcus|scenedesmus|microcystis|euglena|isochrysis|porphyridium|skeletonema|chaetoceros|symbiodinium)|phycosphere|xenic|algal culture|aquaculture|\bculture',regex=True) | ~X.organism.fillna('').str.contains('metagenome|mixed sample|unidentified|uncultured',case=False)&(X.pool=='MG')
HP={'bloom':3,'snow_ice':3,'lichen':3,'biocrust':3,'symbiont_host':3,'acid_hot':3,'hypersaline':3,'pond_wastewater':3,'polar_marine':3,'marine_plankton':1.5,'freshwater':2,'soil_sediment':0.5,'other':0,'lab_culture':0}
X.loc[labvir,'culture']=True
X['hab_pri']=X.habitat.map(HP)
X['nuclear_ok']=X.gsize_mb<=150
X['score']=np.log2(X.cov10.clip(upper=80)+1)+X.hab_pri+np.where(X.dom>=0.7,1,0)-np.where(X.culture,4,0)-np.where(X.nuclear_ok,0,3)
X.to_parquet('/tmp/work/scored.parquet')
print(X[X.cov10>=2].groupby(['habitat']).size())
print(X[(X.alg_share>0.003)].groupby(['habitat']).size())
