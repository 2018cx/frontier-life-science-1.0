import requests,concurrent.futures,pathlib
p=pathlib.Path('/app/data/raw'); b='https://gtexportal.org/api/v2/association/'
def f(x):
 t,d=x; u=b+d; r=requests.get(u,params={'gencodeId':'ENSG00000077238.13','tissueSiteDetailId':t,'datasetId':'gtex_v8','itemsPerPage':250},timeout=16)
 print(t,d,r.status_code,r.text[:530],flush=True)
 if r.ok:
  j=r.json();out=j['data'];pages=j['paging_info']['numberOfPages'];
  for page in range(1,pages):
   r=requests.get(u,params={'gencodeId':'ENSG00000077238.13','tissueSiteDetailId':t,'datasetId':'gtex_v8','itemsPerPage':250,'page':page},timeout=16);out.extend(r.json()['data'])
  import json;(p/f'GTEx_{t}_{d}.json').write_text(json.dumps(out));print(t,d,len(out),flush=True)
with concurrent.futures.ThreadPoolExecutor(6) as e:list(e.map(f,[(t,d) for t in ['Lung','Whole_Blood','Cells_Cultured_fibroblasts'] for d in ['singleTissueEqtl','independentEqtl']]))
