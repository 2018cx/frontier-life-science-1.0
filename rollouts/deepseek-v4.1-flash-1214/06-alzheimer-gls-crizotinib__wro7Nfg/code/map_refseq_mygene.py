import pandas as pd,requests,net,time,json
p=pd.read_csv('/app/analysis/GPL16686_id_gb.tsv',sep='\t',dtype=str).drop_duplicates('ID')
accs=sorted(set(x.split('.')[0] for x in p.GB_ACC.dropna() if str(x).strip()))
out={}
for i in range(0,len(accs),1000):
 q=accs[i:i+1000]
 for z in range(5):
  try:
   r=requests.post('https://mygene.info/v3/query',json={'q':','.join(q),'scopes':'refseq','fields':'entrezgene,symbol','size':1},timeout=60);r.raise_for_status();break
  except Exception:
   if z==4:raise
   time.sleep(2**z)
 for x in r.json():
  if 'notfound' not in x and 'entrezgene' in x:out[x['query']]={'entrez':str(x['entrezgene']),'symbol':x.get('symbol')}
 if (i//1000+1)%5==0:print(i,len(accs),len(out),flush=True)
p['ACC0']=p.GB_ACC.astype(str).str.split('.').str[0]
p['entrez']=p.ACC0.map(lambda a:out.get(a,{}).get('entrez'))
p['symbol']=p.ACC0.map(lambda a:out.get(a,{}).get('symbol'))
p.to_csv('/app/analysis/GPL16686_mapped.tsv',sep='\t',index=False)
print('mapped',p.entrez.notna().sum(),'of',len(p),'unique',p.entrez.nunique())
