import pandas as pd, numpy as np, os, requests, json, time
meta = pd.read_csv('/app/analysis/link1/gse48350_meta.csv')
base='/app/data/raw/gse48350'
mats=[]
for f in meta['file']:
    t=pd.read_csv(os.path.join(base,f), sep='\t', index_col=0)
    mats.append(t['VALUE'].rename(f))
mat=pd.concat(mats, axis=1)
print('matrix', mat.shape)
mat.to_pickle('/app/analysis/link1/gse48350_probe_matrix.pkl')
probes=mat.index.tolist()
json.dump(probes, open('/app/analysis/link1/gpl570_probes.json','w'))
# mygene mapping
rows=[]
for i in range(0,len(probes),900):
    chunk=probes[i:i+900]
    for attempt in range(4):
        try:
            r=requests.post('https://mygene.info/v3/query',
                data={'q':','.join(chunk),'scopes':'reporter','fields':'symbol,name,entrezgene','species':'human'}, timeout=60)
            res=r.json(); break
        except Exception as e:
            print('retry',i,e); time.sleep(3)
    rows.extend(res); print(i,len(res))
json.dump(rows, open('/app/analysis/link1/gpl570_mygene.json','w'))
df=pd.DataFrame(rows).dropna(subset=['symbol']).drop_duplicates('query')[['query','symbol','name','entrezgene']]
df.to_csv('/app/analysis/link1/gpl570_probe_gene_map.csv', index=False)
print('mapped', len(df))
print(df[df['symbol'].isin(['GLS','GLS2'])])
