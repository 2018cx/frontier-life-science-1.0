#!/usr/bin/env python3
import pandas as pd,json,subprocess
r=pd.read_csv('/app/analysis/tables/GSE131404_dendritic_results.csv').set_index('Gene')
r=r[(r.WT_LPS_log2FC>0.5)&(r.WT_LPS_BH<0.05)].sort_values('WT_LPS_p').head(1000)
ids=r.index.tolist();out={}
for i in range(0,len(ids),500):
    body=json.dumps({'ids':ids[i:i+500]})
    raw=subprocess.check_output(['/app/analysis/fetch_url.py','https://rest.ensembl.org/lookup/id','-H','Content-Type: application/json','-H','Accept: application/json','--data',body])
    out.update(json.loads(raw))
rows=[]
for gid in ids:
    x=out.get(gid) or {}
    rows.append({'mouse_gene_id':gid,'mouse_symbol':x.get('display_name'),'biotype':x.get('biotype')})
res=pd.DataFrame(rows)
res.to_csv('/app/analysis/tables/independent_LPS_gene_set_mouse.csv',index=False)
print('Mapped',res.mouse_symbol.notna().sum(),'of',len(res),'unique symbols',res.mouse_symbol.nunique())
print(res.head(20).to_string(index=False))
