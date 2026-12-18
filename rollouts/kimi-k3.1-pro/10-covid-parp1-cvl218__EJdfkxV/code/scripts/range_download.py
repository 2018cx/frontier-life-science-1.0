import argparse, concurrent.futures, hashlib, sys
from pathlib import Path
import requests
p=Path('/app/data/raw/GSE145926_RAW.tar'); size=236001280; chunks=16
chunk=(size+chunks-1)//chunks
def get(i):
    start=i*chunk; end=min(size-1,(i+1)*chunk-1)
    path=p.parent/f'GSE145926_RAW.part{i:02d}'
    if path.exists() and path.stat().st_size==end-start+1:return i,path.stat().st_size,'cached'
    for attempt in range(12):
        try:
            r=requests.get('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145926/suppl/GSE145926_RAW.tar',headers={'Range':f'bytes={start}-{end}'},timeout=(20,180))
            if r.status_code==206 and len(r.content)==end-start+1:
                path.write_bytes(r.content);return i,len(r.content),attempt
        except Exception as e:
            if attempt==11:raise
    raise RuntimeError(str(i))
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    for result in ex.map(get,range(chunks)):print(result,flush=True)
with open(p,'wb') as out:
    for i in range(chunks):
        part=p.parent/f'GSE145926_RAW.part{i:02d}'
        out.write(part.read_bytes())
print('written',p.stat().st_size,'expected',size)
assert p.stat().st_size==size
