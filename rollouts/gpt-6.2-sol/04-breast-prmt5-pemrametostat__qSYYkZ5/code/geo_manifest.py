import requests,concurrent.futures,re
from pathlib import Path
D=Path('/app/data/raw')
ids=[236499,236498,236497,236496,236500,133568,133567,133670,108651,310927,279105,276571,241402,243904,243759,227392,227391,209753,154514]
def f(i):
 g=f'GSE{i}'; u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{i//1000}nnn/{g}/suppl/';
 try:
  r=requests.get(u,timeout=14); a=re.findall('href="([^\"]+)"',r.text); print(g,r.status_code,[x for x in a if x.startswith(g)],flush=True)
 except Exception as e:print(g,e,flush=True)
with concurrent.futures.ThreadPoolExecutor(12) as e:list(e.map(f,ids))
