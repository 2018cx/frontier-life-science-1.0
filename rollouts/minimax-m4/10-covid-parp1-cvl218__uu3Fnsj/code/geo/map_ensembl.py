#!/usr/bin/env python3
import json, sys, time
sys.path.insert(0,'/app/analysis')
import netutil, requests
netutil.install()
sets=json.load(open('/app/analysis/geo/gene_sets.json'))
symbols=sorted({g for genes in sets.values() for g in genes})
out={}
for i in range(0,len(symbols),100):
    chunk=symbols[i:i+100]
    r=requests.post('https://rest.ensembl.org/lookup/symbol/homo_sapiens',json={'symbols':chunk},headers={'Content-Type':'application/json'},timeout=120)
    r.raise_for_status(); out.update(r.json()); print(i,len(chunk),r.status_code,flush=True)
json.dump(out,open('/app/analysis/geo/ensembl_symbol_map.json','w'),indent=1)
missing=[s for s in symbols if s not in out]
print('symbols',len(symbols),'mapped',len(out),'missing',missing)
