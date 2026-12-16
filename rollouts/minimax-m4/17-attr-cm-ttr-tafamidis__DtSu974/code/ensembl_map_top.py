import sys,requests,json,pandas as pd,time
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
res=pd.read_csv('/app/analysis/tables/GSE294021_deseq_all.tsv',sep='\t')
sel=[]
for (cell,trt),d in res.groupby(['cell','treatment']):
 sel += d.sort_values('pvalue').head(60).gene.tolist()
# also all significant genes with large effects, capped
for (cell,trt),d in res.groupby(['cell','treatment']):
 sel += d[(d.padj<.05)&(d.log2FoldChange.abs()>1)].sort_values('pvalue').head(100).gene.tolist()
ids=sorted(set(sel)); print('ids',len(ids))
s=requests.Session(); out={}
for i in range(0,len(ids),500):
 chunk=ids[i:i+500]
 for attempt in range(8):
  try:
   r=s.post('https://rest.ensembl.org/lookup/id',json={'ids':chunk},headers={'Content-Type':'application/json','Accept':'application/json'},timeout=180)
   if r.status_code==200: out.update(r.json()); break
   print('status',r.status_code,r.text[:200],flush=True)
  except Exception as e: print('err',e,flush=True)
  time.sleep(5)
 print('chunk',i,len(out),flush=True)
json.dump(out,open('/app/data/raw/ensembl_gene_lookup_top.json','w'))
rows=[]
for g,d in out.items():
 if not d: continue
 rows.append({'gene':g,'symbol':d.get('display_name'),'description':d.get('description'),'biotype':d.get('biotype')})
pd.DataFrame(rows).to_csv('/app/analysis/tables/ensembl_gene_map_top.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).head(20).to_string())
