import concurrent.futures,requests
from pathlib import Path
p=Path('/app/data/raw'); ids=['rs76992529','rs28933979','rs28933981'];
def f(rs):
 for u in [f'https://rest.ensembl.org/variation/human/{rs}?content-type=application/json',f'https://api.ncbi.nlm.nih.gov/variation/v0/beta/refsnp/{rs[2:]}']:
  try:
   r=requests.get(u,timeout=12);print(rs,r.status_code,len(r.content));
   if r.ok:
    j=r.json(); print(rs,[{k:x.get(k) for k in ('assembly_name','seq_region_name','start','allele_string')} for x in j.get('mappings',[])]);(p/(rs+'.json')).write_bytes(r.content);return
  except Exception as e:print(e)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,ids))
