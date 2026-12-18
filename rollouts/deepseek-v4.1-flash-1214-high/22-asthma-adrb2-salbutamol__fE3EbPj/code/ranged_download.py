import requests, os, sys, time
def download(acc, fn, out, chunk=4*1024*1024):
    url='https://www.ncbi.nlm.nih.gov/geo/download/'
    h=requests.head(url,params={'acc':acc,'format':'file','file':fn},timeout=30,allow_redirects=True)
    h.raise_for_status(); total=int(h.headers.get('Content-Length','0'))
    pos=os.path.getsize(out) if os.path.exists(out) else 0
    if total and pos==total: return
    if total and pos>total: os.remove(out); pos=0
    for start in range(pos,total,chunk):
        end=min(total-1,start+chunk-1)
        for attempt in range(8):
            try:
                rr=requests.get(url,params={'acc':acc,'format':'file','file':fn},headers={'Range':f'bytes={start}-{end}'},timeout=(20,45))
                rr.raise_for_status()
                data=rr.content
                if len(data)!=(end-start+1): raise RuntimeError(f'got {len(data)} expected {end-start+1}')
                with open(out,'ab') as f: f.write(data)
                break
            except Exception as e:
                print(fn,f'{start}-{end}',attempt,repr(e),flush=True)
                time.sleep(2)
        else: raise RuntimeError('failed chunk')
        print(fn, start, end, total, flush=True)
if __name__=='__main__':
 os.makedirs('/app/analysis/data',exist_ok=True)
 acc,fn,name=sys.argv[1:4]
 download(acc,fn,f'/app/analysis/data/{name}.gz')
