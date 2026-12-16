import sys,requests,json,pandas as pd,time
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
res=pd.read_csv('/app/analysis/tables/GSE294021_deseq_all.tsv',sep='\t')
ids=sorted(res.gene.dropna().unique().tolist())
print('ids',len(ids))
# POST lookup in chunks
s=requests.Session(); out={}
for i in range(0,len(ids),500):
 chunk=ids[i:i+500]
 for attempt in range(5):
  try:
   r=s.post('https://rest.ensembl.org/lookup/id',json={'ids':chunk},headers={'Content-Type':'application/json','Accept':'application/json'},timeout=180)
   if r.status_code==200:
    out.update(r.json()); break
   print('status',r.status_code,r.text[:200])
  except Exception as e: print('err',e)
  time.sleep(3)
 print('chunk',i,len(out),flush=True)
json.dump(out,open('/app/data/raw/ensembl_gene_lookup.json','w'))
rows=[]
for g,d in out.items(): rows.append({'gene':g,'symbol':d.get('display_name'),'description':d.get('description'),'biotype':d.get('biotype'),'seq_region':d.get('seq_region_name'),'start':d.get('start'),'end':d.get('end')})
pd.DataFrame(rows).to_csv('/app/analysis/tables/ensembl_gene_map.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).head())
