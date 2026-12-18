import requests, re, os
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352490/suppl/'
t=requests.get(base+'filelist.txt',timeout=30).text
out='/app/analysis/disease/late'; os.makedirs(out,exist_ok=True)
panel=requests.get(base+'GSE352490_panel_feature_annotation.csv.gz',timeout=60)
open(out+'/panel_feature_annotation.csv.gz','wb').write(panel.content)
files=[]
for line in t.splitlines():
    p=line.split('\t')
    if len(p)>=2 and (p[1].endswith('cell_feature_matrix.h5') or p[1].endswith('cell_metadata.csv.gz')):
        files.append(p[1])
print('files',len(files))
from concurrent.futures import ThreadPoolExecutor, as_completed
def get(name):
    gsm=name.split('_')[0]
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{name}'
    dst=out+'/'+name
    if not os.path.exists(dst):
        for attempt in range(3):
            try:
                r=requests.get(url,timeout=120); r.raise_for_status(); open(dst,'wb').write(r.content); break
            except Exception:
                if attempt==2: raise
                import time; time.sleep(5*(attempt+1))
    return name,os.path.getsize(dst)
with ThreadPoolExecutor(max_workers=4) as ex:
    for fut in as_completed([ex.submit(get,n) for n in files]): print(*fut.result(),flush=True)
