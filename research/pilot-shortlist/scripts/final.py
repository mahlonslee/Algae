import pandas as pd, numpy as np, re, json
X=pd.read_parquet('/tmp/work/scored.parquet')
X['euk_free']=((X.euk-X.metazoa-X.fungi)/X.spots).clip(lower=0)
X=X[X.platform.isin(['ILLUMINA','DNBSEQ','BGISEQ','ELEMENT'])]
def ll(t):
    m=re.search(r'lat_lon=([^;]+)',t); return m.group(1) if m else ''
X['lat_lon']=X.text.str.replace('_s_dpl34','').map(ll)
def iso(t):
    for k in ['isolation_source','env_local_scale','env_medium','env_broad_scale','host']:
        m=re.search(k+r'=([^;]+)',t)
        if m and not re.match(r'(?i)not |missing|na$',m.group(1)): return m.group(1)[:70]
    return ''
X['source']=X.text.map(iso)
used=set(); out=[]; site={}
def take(df,slice_,n,per_proj=2,per_genus=99,why=None):
    pc={}; gc={}; k=0
    for acc,r in df.iterrows():
        if k>=n: break
        if acc in used: continue
        p=r.bioproject or r.sra_study
        sk=(str(r.lat_lon)[:9],r.genus) if r.lat_lon else (acc,)
        if pc.get(p,0)>=per_proj or gc.get(r.genus,0)>=per_genus or site.get(sk,0)>=3: continue
        site[sk]=site.get(sk,0)+1
        pc[p]=pc.get(p,0)+1; gc[r.genus]=gc.get(r.genus,0)+1; used.add(acc); k+=1
        out.append(dict(acc=acc,slice=slice_,why=why(r) if why else '',**r.to_dict()))
base=X[~X.culture]
def fmt(r): return f"{r.genus} ({r.cls}) ~{r.cov10:.0f}x est. coverage at 10 Gbp; {r.dom*100:.0f}% of genus-assigned algal reads"
# A coverage-ready discovery
A=base[(base.cov10>=20)&base.nuclear_ok].sort_values('score',ascending=False)
take(A,'A_coverage_ready',45,per_proj=2,per_genus=8,why=lambda r: fmt(r)+f"; habitat {r.habitat}")
# B lineage balanced
B=base[(base.cov10>=3)&(base.gsize_mb<=300)&(base.cls!='Mamiellophyceae')].sort_values('score',ascending=False)
pcls={}
Bl=[]
for acc,r in B.iterrows():
    if pcls.get(r.cls,0)>=6: continue
    pcls[r.cls]=pcls.get(r.cls,0)+1; Bl.append(acc)
take(B.loc[Bl],'B_lineage_balance',32,per_proj=2,why=lambda r: fmt(r)+f"; adds lineage {r.cls}")
# C priority habitats
for h in ['snow_ice','lichen','biocrust','acid_hot','hypersaline','bloom','pond_wastewater','polar_marine']:
    C=base[(base.habitat==h)&(base.pool=='MG')].copy()
    C['cscore']=np.log10(C.use_mbp*(C.alg_share.fillna(0)+0.2*C.euk_free.fillna(0))+1e-9)
    C=C[((C.alg>=1000)&(C.alg_share>=0.001))|((C.euk_free>=0.05)&(C.alg>=200))].sort_values('cscore',ascending=False)
    take(C,'C_habitat_explore',5,per_proj=2,per_genus=2,why=lambda r: f"{r.habitat}: STAT algal share {r.alg_share*100:.2f}%, non-animal/fungal eukaryote share {r.euk_free*100:.1f}%; top alga {r.genus}. STAT likely under-counts here, pre-screen decides")
# F eukaryote-dominated but STAT cannot name the eukaryote
F=base[(base.pool=='MG')&(base.alg_share<0.01)&(base.euk_free>=0.25)&(base.metazoa/base.spots<0.05)&(base.embryo/base.spots<0.05)&(base.fungi/base.spots<0.05)&(base.habitat!='other')&(base.habitat!='soil_sediment')].copy()
F['fscore']=np.log10(F.use_mbp*F.euk_free)+F.hab_pri*0.3
F=F.sort_values('fscore',ascending=False).groupby('organism').head(4)
take(F,'F_unassigned_eukaryote',14,per_proj=2,why=lambda r: f"{r.euk_free*100:.0f}% of reads are eukaryotic but STAT names almost none as a known alga ({r.alg_share*100:.2f}%), with bacteria at {r.bact_share*100:.0f}%; habitat {r.habitat}. Could be an unreferenced alga, or a non-algal protist; pre-screen decides")
# D symbiont hosts
D=X[((X.habitat=='symbiont_host')|(X.pool=='HOSTGEN'))&~X.culture].copy()
D=D[D.alg>=2000]; D['host_genus']=D.organism.str.split().str[0]
D['dscore']=np.log10(D.use_mbp*D.alg_share.fillna(0)+1e-9)
D=D.sort_values('dscore',ascending=False)
take(D,'D_symbiont_host',14,per_proj=2,per_genus=4,why=lambda r: f"photosymbiont host ({r.organism}); symbiont {r.genus} at {r.alg_share*100:.2f}% of reads; organelle and symbiont target" + (" (nuclear genome too large, organelles only)" if not r.nuclear_ok else ""))
# E positive controls
E=X[X.culture&(X.cov10>=30)&X.nuclear_ok].sort_values('cov10',ascending=False)
take(E,'E_positive_control',6,per_proj=1,per_genus=1,why=lambda r: f"known alga {r.genus} with a reference genome, ~{r.cov10:.0f}x; use in batch 4a to check the workflow recovers it")
S=pd.DataFrame(out)
S['gbp_total']=S.mbases/1000; S['gbp_used']=S.use_mbp/1000
S['est_cov_10gbp']=S.cov10.round(1)
for c in ['alg_share','euk_share','euk_free','host_share','bact_share','dom']: S[c]=(S[c]*100).round(3)
cols=['acc','slice','bioproject','sra_study','biosample','organism','habitat','source','lat_lon','geo_loc_name_country_calc','platform','librarylayout','gbp_total','gbp_used','alg_share','genus','cls','dom','genus2','species','gsize_mb','est_cov_10gbp','euk_share','euk_free','host_share','bact_share','pool','why']
S=S[cols].rename(columns={'alg_share':'stat_algal_pct','genus':'dominant_genus','cls':'dominant_class','dom':'genus_dominance_pct','genus2':'second_genus','species':'top_species','gsize_mb':'assumed_genome_mb','euk_share':'stat_euk_pct','euk_free':'stat_euk_non_animal_fungal_pct','host_share':'stat_animal_plant_pct','bact_share':'stat_bacteria_pct','geo_loc_name_country_calc':'country','pool':'library_pool'})
S.loc[S.dominant_genus.isin(['Cyanidioschyzon','Galdieria','Cyanidium']),'dominant_class']='Cyanidiales (Rhodophyta)'
S.insert(0,'rank',range(1,len(S)+1))
S.to_csv('/tmp/work/shortlist.csv',index=False)
print(len(S)); print(S.slice.value_counts()); print(S.dominant_class.value_counts().to_string()); print(S.habitat.value_counts().to_string()); print(S.bioproject.nunique())
