import pandas as pd,requests,sys,json,time
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
r=pd.read_csv('/app/analysis/tables/GSE294021_deseq_contrasts.tsv',sep='\t')
sel=[]
for (cell,c),d in r.groupby(['cell','contrast']): sel+=d.sort_values('pvalue').head(25).gene.tolist()
ids=sorted(set(sel)); print('ids',len(ids))
out={}
for i in range(0,len(ids),500):
 for a in range(6):
  try:
   q=requests.post('https://rest.ensembl.org/lookup/id',json={'ids':ids[i:i+500]},headers={'Content-Type':'application/json','Accept':'application/json'},timeout=180)
   if q.status_code==200: out.update({k:v for k,v in q.json().items() if v});break
  except Exception as e: print(e)
  time.sleep(4)
mp=pd.DataFrame([{'gene':g,'symbol':d.get('display_name'),'description':d.get('description')} for g,d in out.items()])
r=r.merge(mp,on='gene',how='left');r.to_csv('/app/analysis/tables/GSE294021_deseq_contrasts_annotated.tsv',sep='\t',index=False)
for (cell,c),d in r.groupby(['cell','contrast']):
 print('\n',cell,c);print(d.sort_values('pvalue').head(12)[['gene','symbol','log2FoldChange','pvalue','padj']].to_string(index=False))
