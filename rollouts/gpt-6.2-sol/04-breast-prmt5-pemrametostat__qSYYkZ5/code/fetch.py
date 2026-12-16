from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
D=Path('/app/data/raw'); D.mkdir(exist_ok=True,parents=True)
urls={'model.csv':'https://ndownloader.figshare.com/files/51065297','gene_effect.csv':'https://ndownloader.figshare.com/files/51064667','expression.csv':'https://ndownloader.figshare.com/files/51065489','damaging.csv':'https://ndownloader.figshare.com/files/51065747','essential.csv':'https://ndownloader.figshare.com/files/51064916','readme.txt':'https://ndownloader.figshare.com/files/51065795','pemrametostat.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/90241742/SDF'}
def fetch(item):
 n,u=item
 p=D/n
 if p.exists(): return
 import time
 for origin in [u,u.replace('ndownloader.figshare.com/files','api.figshare.com/v2/file/download')]:
  try:
   with requests.get(origin,timeout=(12,45),stream=True) as r:
    print(n,r.status_code,r.headers.get('Content-Length'),flush=True); r.raise_for_status()
    with open(p.with_suffix('.tmp'),'wb') as f:
     for b in r.iter_content(2**20): f.write(b)
    p.with_suffix('.tmp').rename(p); print('DONE',n,p.stat().st_size,flush=True);return
  except Exception as ex: print(n,ex,flush=True)
with ThreadPoolExecutor(8) as e: list(e.map(fetch,urls.items()))
