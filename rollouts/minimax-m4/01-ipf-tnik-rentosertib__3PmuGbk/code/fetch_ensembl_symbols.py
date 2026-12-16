#!/usr/bin/env python3
import requests,json
symbols=['TNIK','COL1A1','COL1A2','COL3A1','ACTA2','CCN2','FN1','POSTN','CTHRC1','HAS1','FAP','PDGFRA']
out={}
for s in symbols:
 r=requests.get('https://rest.ensembl.org/lookup/symbol/homo_sapiens/'+s,headers={'Content-Type':'application/json'},timeout=60)
 print(s,r.status_code,r.text[:300]); out[s]=r.json() if r.status_code==200 else {'error':r.text}
json.dump(out,open('/app/analysis/logs/ensembl_symbol_lookup.json','w'),indent=1)
