import requests,concurrent.futures,json
from pathlib import Path
p=Path('/app/data/raw')
items={str(i):f'https://api.figshare.com/v2/articles/{i}' for i in [21400488,6834731,2931244,2432788,24898296,24898293,12849842,3280057,2042454,2030802,34637286,21583369,28418163,32802350,25351429,23592809,21252728,21640719]}
for a in ['PXD047125','PXD033168','PXD082501','PXD058715','PXD027747','PXD071928']:
 items[a]=f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{a}/files?pageSize=200'
for id in ['NCT03862807','NCT04622046','NCT06128629']:
 items[id]=f'https://clinicaltrials.gov/api/v2/studies/{id}?fields=NCTId,BriefTitle,OutcomeMeasuresModule,DesignInfo,ArmGroup'
items['gwas_rest']='https://www.ebi.ac.uk/gwas/rest/api/efoTraits/EFO_0700065/studies'
def f(t):
 k,u=t
 try:
  r=requests.get(u,timeout=25);r.raise_for_status();j=r.json();(p/(k+'.json')).write_bytes(r.content)
  if k.isdigit():print(k,[(d['name'],d['download_url'],d['size']) for d in j['files']]);
  elif k.startswith('PXD'):
   fs=j if isinstance(j,list) else j.get('_embedded',{}).get('files',[]); print(k,len(fs),[(d.get('fileName'),d.get('fileSize')) for d in fs if not str(d.get('fileName')).lower().endswith(('.raw','.d','.wiff','.wiff.scan'))][:60]);
  elif k.startswith('NCT'):print(k,j.get('protocolSection',{}).get('identificationModule'),[x['title'] for x in j.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[])]);
  elif isinstance(j,dict): print(k,[(x.get('accessionId'),x.get('fullPvalueSet')) for x in j.get('_embedded',{}).get('studies',[])])
 except Exception as e:print(k,e)
with concurrent.futures.ThreadPoolExecutor(max_workers=15) as e:list(e.map(f,items.items()))
