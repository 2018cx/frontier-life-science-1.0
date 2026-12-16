import requests,concurrent.futures,json
from pathlib import Path
symbols='DUSP4 DUSP5 DUSP6 SPRY2 SPRY4 ETV4 ETV5 ACTB GAPDH PPIA RPLP0 TBP HPRT1 BRAF CDKN2A CDKN1A MKI67 CCND1'.split()
def f(s):
 for u in ['https://rest.ensembl.org/lookup/symbol/homo_sapiens/'+s+'?content-type=application/json','https://mygene.info/v3/query?q=symbol:'+s+'&species=human&fields=ensembl']:
  try:
   j=requests.get(u,timeout=5).json(); v=j.get('id');
   if not v:
    ids=next(x['ensembl'] for x in j['hits'] if x.get('ensembl'));v=(ids if isinstance(ids,dict) else ids[0])['gene']
   if v: print(s,v,flush=True);return s,v
  except Exception: pass
 return s,None
with concurrent.futures.ThreadPoolExecutor() as p: out=dict(p.map(f,symbols))
assert all(out.values()),out
Path('/app/data/raw/marker_ensembl.json').write_text(json.dumps(out))
