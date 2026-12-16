import sys,time,json
from pathlib import Path
sys.path.insert(0,'/app/analysis');import net,requests
ids=['3TCT','4HIS','1F41','6SDZ','6SDU','6SDV','6SDW']
out=Path('/app/analysis/structures');out.mkdir(exist_ok=True)
s=requests.Session()
def get(url):
 for a in range(8):
  try:
   r=s.get(url,timeout=90);r.raise_for_status();return r
  except Exception as e: print('retry',url,type(e).__name__);time.sleep(2)
 raise RuntimeError(url)
for id in ids:
 for suffix,url in [
  (id+'.cif',f'https://files.rcsb.org/download/{id}.cif.gz'),
  (id+'_entry.json',f'https://data.rcsb.org/rest/v1/core/entry/{id}'),
  (id+'_polymer_entity_1.json',f'https://data.rcsb.org/rest/v1/core/polymer_entity/{id}/1')]:
  p=out/suffix
  if p.exists() and p.stat().st_size>100:continue
  r=get(url)
  if suffix.endswith('.gz'):
   import gzip;Path(str(p)[:-3]).write_bytes(gzip.decompress(r.content))
  else:p.write_bytes(r.content)
  print(id,suffix,len(r.content))
