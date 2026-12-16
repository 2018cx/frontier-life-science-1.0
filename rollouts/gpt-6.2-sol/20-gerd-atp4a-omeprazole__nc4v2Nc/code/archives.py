from bs4 import BeautifulSoup as B
from pathlib import Path
import requests,concurrent.futures
u={}
for name in ['sulfox','gpase']:
 r=Path('analysis/raw',name+'.html');s=B(r.read_bytes(),'html.parser');u.update({name+'-'+i['alt']+'.png':i['src'] for i in s.select('figure img')})
s=B(requests.get('https://pmc.ncbi.nlm.nih.gov/articles/PMC1420013/',timeout=8).content,'html.parser');print(s.title);u.update({'sew-'+i['alt']+'.png':i['src'] for i in s.select('figure img') if 'alt' in i.attrs});print(u)
def f(x):
 k,v=x
 try:
  r=requests.get(v,timeout=9);print(k,r.status_code,len(r.content),flush=True)
  if r.ok:Path('analysis/raw',k).write_bytes(r.content)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,u.items()))
