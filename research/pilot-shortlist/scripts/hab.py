import pandas as pd, json, re
A=pd.read_parquet('/tmp/work/attr').drop_duplicates('acc').set_index('acc')
KEYS=re.compile(r'isolation_source|env_|host|sample_type|habitat|biome|description|title|geo_loc|lat_lon|depth|material|feature|source|sample_name|organism',re.I)
def txt(j):
    try: d=json.loads(j)
    except: return ''
    out=[]
    for k,v in d.items():
        if KEYS.search(k):
            vv=v if isinstance(v,list) else [v]
            out.append(f"{k.replace('_sam','').split('_ss_')[0]}={'|'.join(map(str,vv))[:120]}")
    return '; '.join(out)
A['text']=A.jattr.map(txt)
A[['text','library_name']].to_parquet('/tmp/work/attrtext.parquet')
