"""Download a large public file with verified HTTP byte ranges and concatenate chunks."""
import sys,os,time,hashlib
from concurrent.futures import ThreadPoolExecutor,as_completed
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests

def download(url,dest,workers=16,chunk_mb=8):
    probe=requests.get(url,headers={'Range':'bytes=0-0'},timeout=120,allow_redirects=True)
    if probe.status_code!=206 or 'content-range' not in probe.headers:
        raise OSError(f'range probe failed: {probe.status_code} {probe.headers}')
    size=int(probe.headers['content-range'].split('/')[-1])
    chunk=chunk_mb*1024*1024
    ranges=[(s,min(s+chunk-1,size-1)) for s in range(0,size,chunk)]
    partdir=dest+'.parts';os.makedirs(partdir,exist_ok=True)
    def get(i,r):
        s,e=r; path=os.path.join(partdir,f'{i:05d}.part')
        want=e-s+1
        if os.path.exists(path) and os.path.getsize(path)==want:return i,want
        for attempt in range(8):
            try:
                resp=requests.get(url,headers={'Range':f'bytes={s}-{e}'},timeout=600)
                if resp.status_code!=206 or len(resp.content)!=want:
                    raise OSError(f'bad range response {resp.status_code} {len(resp.content)} != {want}')
                with open(path+'.tmp','wb') as f:f.write(resp.content)
                os.replace(path+'.tmp',path);return i,want
            except Exception as ex:
                if attempt==7:raise
                time.sleep(2+attempt)
    done=0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs=[ex.submit(get,i,r) for i,r in enumerate(ranges)]
        for f in as_completed(futs):
            i,n=f.result();done+=n
            if (i+1)%8==0:print(f'chunk {i+1}/{len(ranges)} bytes={done}/{size}',flush=True)
    with open(dest+'.tmp','wb') as out:
        for i in range(len(ranges)):
            with open(os.path.join(partdir,f'{i:05d}.part'),'rb') as f:
                while True:
                    b=f.read(1<<20)
                    if not b:break
                    out.write(b)
    if os.path.getsize(dest+'.tmp')!=size:raise OSError('assembled size mismatch')
    os.replace(dest+'.tmp',dest)
    h=hashlib.sha256()
    with open(dest,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    print('done',dest,size,h.hexdigest(),flush=True)

if __name__=='__main__':
    download(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 16,int(sys.argv[4]) if len(sys.argv)>4 else 8)
