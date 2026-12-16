"""Resumable chunked range downloader for an unstable host (ENA FTP-over-HTTPS).
usage: pdl_url.py <url> <out> <total_bytes_cap> <part_bytes> <n_threads>"""
import sys, os, requests, concurrent.futures as cf, time
url, out, cap, pb, n = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
parts=[(a, min(a+pb, cap)-1) for a in range(0, cap, pb)]
d=out+'.parts'; os.makedirs(d, exist_ok=True)
def get(i):
    a,b=parts[i]; p=f"{d}/{i}"; want=b-a+1; t0=time.time()
    while (os.path.getsize(p) if os.path.exists(p) else 0)<want:
        have=os.path.getsize(p) if os.path.exists(p) else 0
        try:
            with requests.get(url, headers={'Range':f'bytes={a+have}-{b}'}, stream=True, timeout=(20,60)) as r:
                if r.status_code!=206: time.sleep(3); continue
                with open(p,'ab') as f:
                    for c in r.iter_content(1<<18): f.write(c)
        except Exception: time.sleep(3)
    return i
with cf.ThreadPoolExecutor(n) as ex: list(ex.map(get, range(len(parts))))
with open(out,'wb') as f:
    for i in range(len(parts)):
        with open(f"{d}/{i}",'rb') as p:
            while True:
                c=p.read(1<<24)
                if not c: break
                f.write(c)
print('done', out, os.path.getsize(out), 'expected', cap, flush=True)
