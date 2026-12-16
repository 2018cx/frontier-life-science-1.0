from tabix_fetch import U,one
import concurrent.futures,requests
# Obtain LDLR location independently of phenotype and use the same window for all endpoints.
r=requests.get('https://rest.ensembl.org/lookup/symbol/homo_sapiens/LDLR',params={'content-type':'application/json'},timeout=15); r.raise_for_status(); j=r.json(); print('LDLR',j['seq_region_name'],j['start'],j['end'],flush=True)
W=[(k+'_LDLR',(u,j['seq_region_name'],j['start']-100000,j['end']+100000)) for k,(u,*_) in U.items() if k!='chr17']
with concurrent.futures.ThreadPoolExecutor(5) as e:list(e.map(one,W))
