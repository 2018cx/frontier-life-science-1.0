import math, os, time
from concurrent.futures import ThreadPoolExecutor, as_completed
import requests
URL='https://ndownloader.figshare.com/files/51064667'
OUT='/app/data/depmap/CRISPRGeneEffect.csv'
SIZE=428678699
CHUNK=16*1024*1024
PARTS=math.ceil(SIZE/CHUNK)
PARTDIR='/app/data/depmap/.gene_effect_parts'
os.makedirs(PARTDIR,exist_ok=True)
def fetch(i):
    start=i*CHUNK; end=min(SIZE-1,start+CHUNK-1)
    path=f'{PARTDIR}/{i:04d}'
    if os.path.exists(path) and os.path.getsize(path)==end-start+1: return i,'cached'
    for attempt in range(6):
        try:
            r=requests.get(URL,headers={'Range':f'bytes={start}-{end}'},timeout=180)
            r.raise_for_status(); cr=r.headers.get('Content-Range','')
            if r.status_code!=206 or not cr.startswith(f'bytes {start}-{end}/'):
                raise RuntimeError(f'bad range {r.status_code} {cr}')
            if len(r.content)!=end-start+1: raise RuntimeError('bad length')
            with open(path,'wb') as f: f.write(r.content)
            return i,len(r.content)
        except Exception:
            if attempt==5: raise
            time.sleep(2**attempt)
with ThreadPoolExecutor(max_workers=24) as ex:
    futs=[ex.submit(fetch,i) for i in range(PARTS)]
    done=0
    for f in as_completed(futs):
        i,n=f.result(); done+=1
        print(f'{done}/{PARTS} part={i} bytes={n}',flush=True)
with open(OUT,'wb') as out:
    for i in range(PARTS):
        with open(f'{PARTDIR}/{i:04d}','rb') as f:
            while True:
                b=f.read(8*1024*1024)
                if not b: break
                out.write(b)
assert os.path.getsize(OUT)==SIZE
print('assembled',OUT,os.path.getsize(OUT),flush=True)
