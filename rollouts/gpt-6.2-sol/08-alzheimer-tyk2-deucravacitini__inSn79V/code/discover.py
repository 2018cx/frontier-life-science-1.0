from concurrent.futures import ThreadPoolExecutor
import requests
urls={
'pubchem':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/deucravacitinib/property/CID,InChIKey,CanonicalSMILES,IsomericSMILES/JSON',
'allen':'https://sea-ad.org/data/',
'allen2':'https://portal.brain-map.org/atlases-and-data/bkp/sea-ad',
's3':'https://sea-ad-single-cell-profiling.s3.amazonaws.com/?list-type=2&max-keys=100',
'cellxgene':'https://api.cellxgene.cziscience.com/curation/v1/collections',
'geo':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352490/suppl/',
'radc':'https://www.radc.rush.edu/docs/var/detail.htm?category=Pathology&variable=tdp43',
'patent':'https://files.rcsb.org/download/6NZP.cif',
}
def get(item):
 k,v=item
 try:
  r=requests.get(v,timeout=15); print(k,r.status_code,len(r.content),r.url, r.text[:600] if k in ('s3','pubchem','geo') else ''); open('/app/data/discovery_'+k,'wb').write(r.content)
 except Exception as e: print(k,e)
with ThreadPoolExecutor(max_workers=10) as t: list(t.map(get,urls.items()))
