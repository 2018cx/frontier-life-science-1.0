import sys,os,time,json,requests
sys.path.insert(0,os.path.dirname(__file__)); import dns_resolve
ips=['216.239.32.21','216.239.38.21']
tissues=['Artery_Aorta','Artery_Coronary','Artery_Tibial','Heart_Left_Ventricle','Heart_Atrial_Appendage','Brain_Cortex','Whole_Blood']
def get(path,params,out):
 last=None
 for k in range(12):
  dns_resolve._cache['gtexportal.org']=ips[k%2]
  try:
   r=requests.get('https://gtexportal.org/api/v2'+path,params=params,timeout=40)
   if r.status_code==200:
    open(out,'w').write(r.text);return r.json()
   last=f'{r.status_code} {r.text[:100]}'
  except Exception as e:last=repr(e)
  time.sleep(2)
 raise RuntimeError(last)
for t in tissues:
 a=get('/association/independentEqtl',{'gencodeId':'ENSG00000151067.21','tissueSiteDetailId':t,'datasetId':'gtex_v8','itemsPerPage':250,'page':0},f'data/gtex_indep_{t}.json')
 b=get('/association/singleTissueEqtl',{'gencodeId':'ENSG00000151067.21','tissueSiteDetailId':t,'datasetId':'gtex_v8','itemsPerPage':250,'page':0},f'data/gtex_sig_{t}.json')
 print(t,'indep',len(a.get('data',[])),'sig',len(b.get('data',[])),b.get('paging_info'),flush=True)
