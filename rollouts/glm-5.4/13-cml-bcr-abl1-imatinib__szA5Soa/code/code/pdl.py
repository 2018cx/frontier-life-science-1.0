"""Parallel HTTP range downloader for figshare file ids (figshare throttles single long connections).
usage: pdl.py <figshare_file_id> <out_path> <n_parts>"""
import sys, os, requests, concurrent.futures as cf, time
fid, out, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
url=f"https://plus.figshare.com/ndownloader/files/{fid}"  # replaced by final S3 url once resolved
size=0; url_final=url
for attempt in range(60):   # figshare answers 202 while it prepares the file
    try:
        r=requests.get(url, headers={'Range':'bytes=0-0'}, allow_redirects=True, timeout=(30,120), stream=True)
        if r.status_code in (200,206) and ('Content-Range' in r.headers or int(r.headers.get('Content-Length','0'))>0):
            size=int(r.headers['Content-Range'].split('/')[-1]) if 'Content-Range' in r.headers else int(r.headers['Content-Length']); url_final=r.url; break
    except Exception as e: pass
    time.sleep(10)
r.close()
print('size', size, flush=True)
step=size//n
parts=[(i*step, (size-1 if i==n-1 else (i+1)*step-1)) for i in range(n)]
os.makedirs(out+'.parts', exist_ok=True)
def get(i):
    a,b=parts[i]; p=f"{out}.parts/{i}"
    have=os.path.getsize(p) if os.path.exists(p) else 0
    want=b-a+1
    while have<want:
        try:
            with requests.get(url_final, headers={'Range':f'bytes={a+have}-{b}'}, stream=True, timeout=(30,120)) as r:
                if r.status_code not in (200,206): time.sleep(5); continue
                with open(p,'ab') as f:
                    for c in r.iter_content(1<<20): f.write(c)
        except Exception as e:
            time.sleep(5)
        have=os.path.getsize(p)
    return i
t0=time.time()
with cf.ThreadPoolExecutor(n) as ex: list(ex.map(get, range(n)))
with open(out,'wb') as f:
    for i in range(n):
        with open(f"{out}.parts/{i}",'rb') as p:
            while True:
                c=p.read(1<<24)
                if not c: break
                f.write(c)
print('done', out, os.path.getsize(out), 'expected', size, 'secs', round(time.time()-t0), flush=True)
if os.path.getsize(out)!=size: print('SIZE MISMATCH', flush=True)
