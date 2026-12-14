import requests,os,sys,time,concurrent.futures,hashlib,subprocess
BASE='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics'
files=[
 ('GCST90319904',f'{BASE}/GCST90319001-GCST90320000/GCST90319904/GCST90319904.tsv.gz'),
 ('GCST90319906',f'{BASE}/GCST90319001-GCST90320000/GCST90319906/GCST90319906.tsv.gz'),
 ('GCST90428600',f'{BASE}/GCST90428001-GCST90429000/GCST90428600/GCST90428600.tsv.gz'),
]
outdir='/app/analysis/raw_gwas'
os.makedirs(outdir,exist_ok=True)

def get_size(url):
    for attempt in range(30):
        try:
            r=requests.get(url,headers={'Range':'bytes=0-0'},stream=True,timeout=60)
            size=int(r.headers.get('Content-Range','/0').split('/')[-1]); r.close()
            if size>0:return size
        except Exception as e:
            print('size retry',attempt,type(e).__name__,flush=True); time.sleep(2)
    raise RuntimeError('cannot get size '+url)

def download_part(args):
    url,start,end,path=args
    expected=end-start+1
    for attempt in range(40):
        try:
            r=requests.get(url,headers={'Range':f'bytes={start}-{end}'},stream=True,timeout=120)
            if r.status_code!=206:
                r.close(); raise RuntimeError(f'status {r.status_code}, expected 206')
            n=0
            with open(path+'.part','wb') as f:
                for chunk in r.iter_content(1024*256):
                    if chunk: f.write(chunk); n+=len(chunk)
            r.close()
            if n!=expected: raise RuntimeError(f'length {n}, expected {expected}')
            os.replace(path+'.part',path)
            print('part',os.path.basename(path),n,flush=True)
            return path
        except Exception as e:
            print('part retry',os.path.basename(path),attempt,type(e).__name__,str(e)[:150],flush=True)
            time.sleep(min(2+attempt,10))
    raise RuntimeError('failed '+path)

for acc,url in files:
    final=f'{outdir}/{acc}.tsv.gz'
    if os.path.exists(final):
        print('exists',final,os.path.getsize(final),flush=True); continue
    size=get_size(url); n=24; bounds=[(size*i//n,size*(i+1)//n-1) for i in range(n)]
    partdir=f'{outdir}/{acc}.parts'; os.makedirs(partdir,exist_ok=True)
    args=[(url,s,e,f'{partdir}/{i:03d}') for i,(s,e) in enumerate(bounds)]
    print('DOWNLOAD',acc,size,'parts',n,flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=24) as ex:
        list(ex.map(download_part,args))
    tmp=final+'.assembling'
    with open(tmp,'wb') as out:
        for i in range(n):
            with open(f'{partdir}/{i:03d}','rb') as f:
                while True:
                    b=f.read(1024*1024)
                    if not b: break
                    out.write(b)
    os.replace(tmp,final)
    print('ASSEMBLED',final,os.path.getsize(final),flush=True)
