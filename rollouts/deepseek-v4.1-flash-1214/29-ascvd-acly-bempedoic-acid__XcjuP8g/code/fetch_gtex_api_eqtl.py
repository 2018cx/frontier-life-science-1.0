import sys,requests,json,time; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
params={'gencodeId':'ENSG00000131473.16','datasetId':'gtex_v8','itemsPerPage':100000}
r=requests.get('https://gtexportal.org/api/v2/association/singleTissueEqtl',params=params,timeout=120); print(r.status_code,len(r.content)); d=r.json(); x=d['data']; print('n',len(x),'paging',d.get('paging_info'))
open('/app/data/raw/gtex_acly_singleTissueEqtl.json','w').write(json.dumps(x,indent=2))
# group top tissue
by={}
for a in x:
 t=a['tissueSiteDetailId']; by.setdefault(t,[]).append(a)
for t,aa in by.items():
 aa.sort(key=lambda z:z['pValue']); print(t,len(aa),aa[0]['snpId'],aa[0]['pos'],aa[0]['pValue'],aa[0]['nes'])
