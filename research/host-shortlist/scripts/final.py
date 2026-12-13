# Select the second-wave host shortlist. Reads /tmp/work/joined2.parquet, writes /tmp/work/host_shortlist.csv
import pandas as pd, numpy as np, re, json, os
X=pd.read_parquet('/tmp/work/joined2.parquet')
X['alg_mbp10']=X.use_mbp*X.alg_share
X['covfull']=X.mbases*X.dom_share/X.gsize_mb
X['euk_free']=((X.euk-X.metazoa-X.fungi-X.embryo)/X.spots).clip(lower=0)
X['bact_share']=X.bact/X.spots; X['euk_share']=X.euk/X.spots
X['host_share']=(X.metazoa+X.embryo)/X.spots
# --- BioSample text (same keyword fields as wave 1's hab.py)
KEYS=re.compile(r'isolation_source|env_|host|sample_type|habitat|biome|description|title|geo_loc|lat_lon|depth|material|feature|source|sample_name|organism|latitude|longitude|country',re.I)
def txt(j):
    try: d=json.loads(j)
    except Exception: return ''
    out=[]
    for k,v in d.items():
        if KEYS.search(k):
            vv=v if isinstance(v,list) else [v]
            out.append(f"{k.replace('_sam','').split('_ss_')[0]}={'|'.join(map(str,vv))[:120]}")
    return '; '.join(out)
X['text']=X.jattr.map(txt)
def ll(t):
    m=re.search(r'lat_lon=([^;]+)',t)
    if m: return m.group(1)
    a=re.search(r'latitude[^=]*=([-\d.]+)',t); b=re.search(r'longitude[^=]*=([-\d.]+)',t)
    return f"{a.group(1)} {b.group(1)}" if a and b else ''
X['lat_lon']=X.text.map(ll)
def iso(t):
    for k in ['isolation_source','env_local_scale','env_medium','habitat','env_broad_scale','host','tissue','geographic_location__region_and_locality']:
        m=re.search(k+r'[^=;]*=([^;]+)',t)
        if m and not re.match(r'(?i)not |missing|na$|unknown',m.group(1)): return m.group(1)[:70]
    return ''
X['source']=X.text.map(iso)
# --- which hosts count as photosymbiotic. Ciliates, molluscs, acoels and amphibians only for known algal-symbiont taxa;
# other ciliates, rotifers, copepods, Trichoplax etc. are fed lab algae (Chlamydomonas, Rhodomonas ...).
SYMB_ORG=r'bursaria|tritobursaria|Stentor|Euplotes daidaleos|Climacostomum|Ophrydium|Mesodinium|Tridacna|Hippopus|Elysia|Plakobranchus|Fragum|Corculum|Symsagittifera|Convolutriloba|Waminoa|Amphiscolops|Ambystoma|Hydra viridissima|Chlorohydra|Lissoclinum|Trididemnum|Diplosoma|Azolla|Geosiphon|Paulinella|Spongilla|Ephydatia|Acantharea|Collozoum|Sphaerozoum'
ALWAYS={'lichen_fungus','cnidarian','coral_reef_water','sponge','foram_radiolarian','bryophyte','aquatic_plant'}
X['symbiotic']=X.host_group.isin(ALWAYS)|X.organism.str.contains(SYMB_ORG,case=False,regex=True)|((X.pool=='HOSTMG')&~X.host_group.isin(['host_metagenome_other','land_plant']))
# --- lab culture / feed and STAT reference artefacts
LABFEED={'Chlamydomonas','Rhodomonas','Tetradesmus','Dunaliella','Tetraselmis','Isochrysis','Tisochrysis','Chaetoceros','Nannochloropsis','Microchloropsis','Pavlova','Diacronema','Cryptomonas','Raphidocelis','Auxenochlorella','Phaeodactylum'}
ARTEFACT={'Emiliania','Volvox','Chondrus','Guillardia'}   # single-genus hits at <0.1% across unrelated animals: likely contaminated references
T=(X.organism.fillna('')+' ; '+X.text+' ; '+X.library_name.fillna('')).str.lower()
X['culture']=T.str.contains(r'phycosphere|xenic|algal culture|aquaculture|\bculture[ds]?\b',regex=True)
X['labfeed']=X.genus.isin(LABFEED)&~X.symbiotic
X['artefact']=X.genus.isin(ARTEFACT)&(X.alg_share<1e-3)&~X.host_group.isin(['sponge','cnidarian','ascidian'])&(X.pool=='HOSTGEN')
X['nuclear_ok']=X.gsize_mb<=150
wave1=pd.read_csv(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','pilot-shortlist','algae_pilot_shortlist.csv'))
W1=set(wave1.acc)|{'SRR32674780'}; W1P=set(wave1.bioproject.dropna()); W1S=set(wave1.biosample.dropna())
X=X[~X.index.isin(W1)&~X.biosample.isin(W1S)]   # same specimen re-sequenced counts as a duplicate
X=X[X.platform.isin(['ILLUMINA','DNBSEQ','BGISEQ','ELEMENT'])]
used=set(); usedS=set(); out=[]
def take(df,slice_,n,per_proj=2,per_group=99,why=None):
    pc={}; gc={}; k=0
    for acc,r in df.iterrows():
        if k>=n: break
        if acc in used: continue
        p=r.bioproject or r.sra_study
        if pc.get(p,0)>=per_proj or gc.get(r.host_group,0)>=per_group or r.biosample in usedS: continue
        usedS.add(r.biosample); pc[p]=pc.get(p,0)+1; gc[r.host_group]=gc.get(r.host_group,0)+1; used.add(acc); k+=1
        out.append(dict(acc=acc,slice=slice_,why=why(r) if why else '',**r.to_dict()))
base=X[X.symbiotic&~X.labfeed&~X.artefact]
def w1(r): return '; BioProject also in wave 1' if r.bioproject in W1P else ''
def cls(r): return 'Symbiodiniaceae (Dinophyceae)' if r.sym else r.cls
# G: enough of one alga for a nuclear genome at the 10 Gbp cap
G=base[(base.cov10>=3)&base.nuclear_ok&(base.dom>=0.5)].sort_values('cov10',ascending=False)
take(G,'G_host_nuclear',20,why=lambda r: f"{r.genus} ({cls(r)}) ~{r.cov10:.0f}x est. nuclear coverage at 10 Gbp in a {r.host_group.replace('_',' ')} sample ({r.organism}); {r.dom*100:.0f}% of genus-assigned algal reads"+(f"; ~{r.covfull:.0f}x if the whole {r.mbases/1000:.0f} Gbp run were used" if r.mbases>12000 else '')+w1(r))
# H: photobiont marker and organelle targets, quota per host group
QUOTA={'lichen_fungus':10,'cnidarian':6,'coral_reef_water':4,'sponge':6,'bryophyte':6,'aquatic_plant':6,'ciliate':4,'mollusc':3,'amphibian':2,'acoel_flatworm':2,'fern':2,'ascidian':3,'foram_radiolarian':2,'other_protist':2}
# lichens get a lower bar: STAT has few photobiont references (Trebouxia, Asterochloris), so it under-counts them
H=base[(base.alg>=5000)&((base.alg_mbp10>=3)|((base.host_group=='lichen_fungus')&(base.alg_mbp10>=1)))].sort_values('alg_mbp10',ascending=False)
for g,q in QUOTA.items():
    take(H[H.host_group==g],'H_photobiont_marker',q,why=lambda r: f"{r.host_group.replace('_',' ')} ({r.organism}): {r.alg_mbp10:.0f} Mbp of algal reads at 10 Gbp, top alga {r.genus} ({cls(r)}, {r.dom*100:.0f}%); 18S/rbcL markers and plastid/mito target, nuclear only ~{r.cov10:.1f}x"+(" (dinoflagellate nuclear genome too large)" if not r.nuclear_ok else '')+w1(r))
S=pd.DataFrame(out)
S['habitat']='symbiont_host'
S['gbp_total']=S.mbases/1000; S['gbp_used']=S.use_mbp/1000
S['est_cov_10gbp']=S.cov10.round(2); S['alg_mbp_10gbp']=S.alg_mbp10.round(1)
for c in ['alg_share','euk_share','euk_free','host_share','bact_share','dom']: S[c]=(S[c]*100).round(4)
S['cls']=[cls(r) for r in S.itertuples()]
cols=['acc','slice','bioproject','sra_study','biosample','organism','habitat','source','lat_lon','geo_loc_name_country_calc','platform','librarylayout','gbp_total','gbp_used','alg_share','genus','cls','dom','genus2','species','gsize_mb','est_cov_10gbp','euk_share','euk_free','host_share','bact_share','pool','host_group','alg_mbp_10gbp','why']
S=S[cols].rename(columns={'alg_share':'stat_algal_pct','genus':'dominant_genus','cls':'dominant_class','dom':'genus_dominance_pct','genus2':'second_genus','species':'top_species','gsize_mb':'assumed_genome_mb','euk_share':'stat_euk_pct','euk_free':'stat_euk_non_animal_fungal_pct','host_share':'stat_animal_plant_pct','bact_share':'stat_bacteria_pct','geo_loc_name_country_calc':'country','pool':'library_pool'})
S.insert(0,'rank',range(1,len(S)+1))
S.to_csv('/tmp/work/host_shortlist.csv',index=False)
print(len(S)); print(S.slice.value_counts().to_string()); print(S.host_group.value_counts().to_string()); print(S.dominant_class.value_counts().to_string()); print(S.bioproject.nunique(), S.gbp_used.sum())
