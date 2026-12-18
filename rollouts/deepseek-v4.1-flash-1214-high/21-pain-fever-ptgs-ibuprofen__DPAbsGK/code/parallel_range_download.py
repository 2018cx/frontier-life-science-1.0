import requests, concurrent.futures, os, sys, time
def download(url,out,n=12):
    head=requests.head(url,timeout=30,allow_redirects=True)
    size=int(head.headers['Content-Length'])
    print('SIZE',out,size,flush=True)
    ranges=[]
    step=(size+n-1)//n
    for i in range(n):
        a=i*step; b=min(size-1,(i+1)*step-1); ranges.append((i,a,b))
    def get(t):
        i,a,b=t
        for attempt in range(5):
            try:
                r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=120)
                if r.status_code==206 and len(r.content)==b-a+1:
                    print('chunk',i,len(r.content),flush=True); return i,r.content
            except Exception as e: print('retry',i,e,flush=True)
            time.sleep(2)
        raise RuntimeError((i,a,b))
    with concurrent.futures.ThreadPoolExecutor(max_workers=n) as ex:
        parts=dict(ex.map(get,ranges))
    with open(out,'wb') as f:
        for i in range(n): f.write(parts[i])
    print('DONE',out,os.path.getsize(out),flush=True)
for url,out in [
 ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE199nnn/GSE199231/matrix/GSE199231_series_matrix.txt.gz','/app/analysis/geo199/GSE199231_series_matrix.txt.gz'),
 ('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE34nnn/GSE34673/matrix/GSE34673_series_matrix.txt.gz','/app/analysis/geo346/GSE34673_series_matrix.txt.gz')]:
 try: download(url,out,12)
 except Exception as e: print('FAIL',out,e)
