import requests,net,concurrent.futures,time
items=[]
for acc in ['GSE189047','GSE134676','GSE75793','GSE11848']:
 items.append((f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/matrix/{acc}_series_matrix.txt.gz',f'/app/analysis/{acc}_matrix.gz'))
def f(x):
 u,p=x;t=time.time();r=requests.get(u,timeout=(30,180));r.raise_for_status();open(p,'wb').write(r.content);return p,len(r.content),round(time.time()-t,1)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 for x in ex.map(f,items):print(*x)
