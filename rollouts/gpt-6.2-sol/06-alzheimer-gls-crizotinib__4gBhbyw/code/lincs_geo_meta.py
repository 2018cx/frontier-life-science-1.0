from fetch import fetch
from concurrent.futures import ThreadPoolExecutor
p=[]
for a in ('701','927'):
 for line in open('data/raw/lin'+a+'.soft'):
  if line.startswith('!Series_supplementary_file'):
   url=line.strip().split(' = ')[1].replace('ftp://','https://');fn=url.split('/')[-1]
   if any(x in fn for x in ('sig_info','pert_info','sig_metrics')):p.append((fn,url+'?download=1'))
with ThreadPoolExecutor() as t:list(t.map(fetch,p))
