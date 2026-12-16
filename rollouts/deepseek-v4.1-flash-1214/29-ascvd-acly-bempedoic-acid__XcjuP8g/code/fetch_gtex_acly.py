import sys,requests,json,time; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# GTEx API: fetch gene and tissue list, then all median TPM records
def get(u,params=None):
 for i in range(5):
  try:
   r=requests.get(u,params=params,timeout=60)
   if r.status_code==200:return r
  except Exception as e: print(type(e).__name__)
  time.sleep(2)
 raise RuntimeError(u)
r=get('https://gtexportal.org/api/v2/reference/gene',params={'geneId':'ACLY','datasetId':'gtex_v8'})
print(r.status_code,len(r.content)); print(r.text[:1000]); open('/app/data/raw/gtex_acly_gene.json','wb').write(r.content); gene=r.json()['data'][0]; gid=gene['gencodeId']; print('gene',gene)
r=get('https://gtexportal.org/api/v2/dataset/tissueSiteDetail'); tissues=r.json()['data']
open('/app/data/raw/gtex_tissues.json','w').write(json.dumps(tissues,indent=2))
ids=[x['tissueSiteDetailId'] for x in tissues]
rows=[]
for q in [[],ids]:
 if not q: continue
 for i in range(0,len(q),20):
  params=[('gencodeId',gid),('datasetId','gtex_v8')]+[('tissueSiteDetailId',x) for x in q[i:i+20]]
  rr=get('https://gtexportal.org/api/v2/expression/medianGeneExpression?'+requests.compat.urlencode(params))
  dat=rr.json().get('data',[]); print('batch',i,len(dat)); rows.extend(dat)
print('total',len(rows),'tissues',len(set(x['tissueSiteDetailId'] for x in rows)))
open('/app/data/raw/gtex_acly_median.json','w').write(json.dumps(rows,indent=2))
