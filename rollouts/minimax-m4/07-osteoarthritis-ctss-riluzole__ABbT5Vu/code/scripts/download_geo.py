import dns_patch, requests, sys, os, time
from concurrent.futures import ThreadPoolExecutor
acc=sys.argv[1]
outdir=f'/app/analysis/data/{acc}'
os.makedirs(outdir,exist_ok=True)
text=open(f'/app/analysis/data/{acc}_family.soft').read()
urls=[]
for line in text.splitlines():
    if line.startswith('!Sample_supplementary_file') and ' = ' in line:
        u=line.split(' = ',1)[1].replace('ftp://','https://')
        if u!='NONE': urls.append(u)
def get(u):
    path=os.path.join(outdir,u.rsplit('/',1)[1])
    if os.path.exists(path) and os.path.getsize(path)>0: return path,'cached',os.path.getsize(path)
    for attempt in range(8):
        try:
            with requests.get(u,stream=True,timeout=(30,300)) as r:
                if r.status_code!=200: raise RuntimeError(f'status {r.status_code}')
                tmp=path+'.part'
                with open(tmp,'wb') as f:
                    for chunk in r.iter_content(1<<20):
                        if chunk: f.write(chunk)
                os.replace(tmp,path)
            return path,'downloaded',os.path.getsize(path)
        except Exception as e:
            err=repr(e); time.sleep(2+attempt)
    return path,'FAILED '+err,0
with ThreadPoolExecutor(max_workers=4) as ex:
    for x in ex.map(get,urls):
        print('\t'.join(map(str,x)),flush=True)
