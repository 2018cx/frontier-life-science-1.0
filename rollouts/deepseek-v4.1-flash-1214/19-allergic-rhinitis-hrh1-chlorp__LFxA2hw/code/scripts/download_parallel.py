#!/usr/bin/env python3
import sys, os, time, argparse, concurrent.futures, threading
sys.path.insert(0, os.path.dirname(__file__))
try:
    import dns_bootstrap; dns_bootstrap.install()
except Exception: pass
import requests

def get_size(url):
    for a in range(8):
        try:
            r=requests.get(url,headers={'Range':'bytes=0-0'},timeout=(20,45))
            if r.status_code in (429,500,502,503,504): raise IOError(f'HTTP {r.status_code}')
            r.raise_for_status(); cr=r.headers.get('Content-Range')
            if cr and '/' in cr: return int(cr.rsplit('/',1)[1])
            return int(r.headers['Content-Length'])
        except Exception:
            if a==7: raise
            time.sleep(min(60,5*2**a))

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('url'); ap.add_argument('out'); ap.add_argument('--threads',type=int,default=8); ap.add_argument('--chunk',type=int,default=524288)
    a=ap.parse_args(); size=get_size(a.url); print('size',size,flush=True)
    os.makedirs(os.path.dirname(a.out) or '.',exist_ok=True)
    mode='r+b' if os.path.exists(a.out) and os.path.getsize(a.out)==size else 'w+b'
    with open(a.out,mode) as f:
        if mode=='w+b': f.truncate(size)
    todo=[]
    for off in range(0,size,a.chunk):
        n=min(a.chunk,size-off); fd=os.open(a.out,os.O_RDONLY); b=os.pread(fd,1,off); os.close(fd)
        # Resume blocks not yet written (all-zero preallocation).
        if not b or b == b'\x00': todo.append(off)
    print('remaining chunks',len(todo),flush=True)
    done=0; start=time.time(); lock=threading.Lock()
    def fetch(off):
        end=min(size-1,off+a.chunk-1); want=end-off+1
        for attempt in range(12):
            try:
                r=requests.get(a.url,headers={'Range':f'bytes={off}-{end}'},timeout=(30,90))
                if r.status_code in (429,500,502,503,504): raise IOError(f'HTTP {r.status_code}')
                r.raise_for_status(); b=r.content
                if len(b)!=want: raise IOError(f'{len(b)} != {want}')
                fd=os.open(a.out,os.O_WRONLY); os.pwrite(fd,b,off); os.close(fd); return want
            except Exception as e:
                if attempt==11: raise
                time.sleep(min(90,5*2**attempt))
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.threads) as ex:
        futs=[ex.submit(fetch,o) for o in todo]
        for i,fu in enumerate(concurrent.futures.as_completed(futs),1):
            done+=fu.result()
            if i%10==0 or i==len(futs):
                dt=max(.001,time.time()-start); print(f'{i}/{len(futs)} chunks {done/(size or 1):.1%} {done/1024/dt:.0f} KiB/s',flush=True)
    print('complete',os.path.getsize(a.out))
if __name__=='__main__': main()
