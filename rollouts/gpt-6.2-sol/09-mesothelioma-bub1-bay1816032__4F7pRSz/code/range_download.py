import requests, concurrent.futures, pathlib, hashlib,sys,time
release=requests.get('https://api.figshare.com/v2/articles/27993248',timeout=20).json()
root=pathlib.Path('/app/data/raw')
name=sys.argv[1]; record=next(f for f in release['files'] if f['name']==name)
size=record['size']; start=time.monotonic(); chunk=3_000_000
parts=root/(name+'.parts'); parts.mkdir(exist_ok=True)
# Resolve the signed public URL once; S3 supports HTTP byte ranges.
url=record['download_url']
def get(i):
    lo=i*chunk; hi=min(size,(i+1)*chunk)-1
    path=parts/f'{i:03d}'
    if path.exists() and path.stat().st_size==hi-lo+1:return path
    for attempt in range(5):
        try:
            rr=requests.get(url,headers={'Range':f'bytes={lo}-{hi}'},timeout=(15,45)); rr.raise_for_status()
            assert rr.headers.get('Content-Range')==f'bytes {lo}-{hi}/{size}' and len(rr.content)==hi-lo+1,(rr.headers.get('Content-Range'),len(rr.content))
            path.write_bytes(rr.content)
            if i%10==0: print(name,i,round(time.monotonic()-start,1),flush=True)
            return path
        except Exception as e:
            print('retry',name,i,attempt,str(e).split(" for url")[0][:100],flush=True)
    raise RuntimeError(i)
with concurrent.futures.ThreadPoolExecutor(max_workers=18) as pool:
    paths=list(pool.map(get,range((size+chunk-1)//chunk)))
md5=hashlib.md5()
with (root/(name+'.assembling')).open('wb') as f:
    for path in paths:
        contents=path.read_bytes();md5.update(contents);f.write(contents)
assert md5.hexdigest()==record['computed_md5']
(root/(name+'.assembling')).replace(root/name)
print(name,size,md5.hexdigest(),'seconds',time.monotonic()-start,flush=True)
