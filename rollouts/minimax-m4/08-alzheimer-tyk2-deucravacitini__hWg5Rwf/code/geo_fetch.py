import sys,time,os
sys.path.insert(0,'/app/analysis'); import net; net.install()
import requests
acc=sys.argv[1]; out=sys.argv[2] if len(sys.argv)>2 else '/app/data/raw'
os.makedirs(out,exist_ok=True)
urls=[f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=full',f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=all&form=text&view=full']
for j,u in enumerate(urls):
 r=requests.get(u,timeout=120); print(j,r.status_code,len(r.content),r.url); open(f'{out}/{acc}_{j}.txt','wb').write(r.content)
