import requests, concurrent.futures, json
u='https://gtexportal.org/api/v2/association/singleTissueEqtl'
base={'gencodeId':'ENSG00000007171.16','datasetId':'gtex_v8','itemsPerPage':1000}
def get(p):
 r=requests.get(u,params={**base,'page':p},timeout=60); r.raise_for_status(); return r.json()
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex: pages=list(ex.map(get,range(6)))
d=[]
for x in pages:d.extend(x['data'])
json.dump({'data':d},open('/app/analysis/gtex_nos2_all.json','w'))
print(len(d),len({(x['variantId'],x['tissueSiteDetailId']) for x in d}))
from collections import Counter
print('tissues',len(Counter(x['tissueSiteDetailId'] for x in d)))
print('top unique variants by p')
for x in sorted(d,key=lambda z:z['pValue'])[:10]:print(x['snpId'],x['pValue'],x['tissueSiteDetailId'],x['nes'],x['variantId'])
