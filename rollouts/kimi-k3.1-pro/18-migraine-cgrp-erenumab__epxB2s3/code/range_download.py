import requests, concurrent.futures, os, sys, time, json, gzip, hashlib
base='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
files={
'GCST90000016':'GCST90000001-GCST90001000/GCST90000016/harmonised/GCST90000016.h.tsv.gz',
'GCST90129450':'GCST90129001-GCST90130000/GCST90129450/harmonised/GCST90129450.h.tsv.gz',
'GCST90475837':'GCST90475001-GCST90476000/GCST90475837/harmonised/GCST90475837.h.tsv.gz'}
for acc,path in files.items():
    dest='/app/data/raw/'+acc+'.h.tsv.gz'
    url=base+path
    r=requests.head(url,timeout=40); r.raise_for_status()
    size=int(r.headers['Content-Length'])
    chunk=8_000_000
    ranges=[(n,min(n+chunk,size)-1) for n in range(0,size,chunk)]
    def fetch(pair):
        n,end=pair
        for attempt in range(4):
            try:
                r=requests.get(url,headers={'Range':f'bytes={n}-{end}'},timeout=120)
                if r.status_code!=206 or len(r.content)!=end-n+1: raise RuntimeError((r.status_code,len(r.content),end-n+1))
                return n,r.content
            except Exception as e:
                if attempt==3:raise
                time.sleep(1)
    t=time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=16) as pool:
        results=list(pool.map(fetch,ranges))
    with open(dest,'wb') as out:
        for n,b in results:
            out.seek(n);out.write(b)
    assert os.path.getsize(dest)==size
    f.flush()
    os.fsync(f.fileno())
    with gzip.open(dest,'rb') as f:
        while f.read(16_000_000):pass
    print(json.dumps({'accession':acc,'bytes':size,'gzip':'valid','seconds':round(time.time()-t,2),'md5':hashlib.md5(open(dest,'rb').read()).hexdigest()}),flush=True)
