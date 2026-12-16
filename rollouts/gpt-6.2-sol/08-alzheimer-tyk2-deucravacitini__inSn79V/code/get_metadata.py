import requests, re
from concurrent.futures import ThreadPoolExecutor
b='https://sea-ad-single-cell-profiling.s3.amazonaws.com/'
def meta(region):
 k=f'{region}/RNAseq/SEAAD_{region}_RNAseq_final-nuclei_metadata.2026-06-22.csv'
 r=requests.get(b+k,stream=True,timeout=20); print(region,r.status_code, r.headers.get('Content-Length'),next(r.iter_lines())[:7000],flush=True)
def keys(prefix):
 t=requests.get(b,params={'list-type':2,'prefix':prefix,'delimiter':'/'},timeout=25).text
 print(prefix,re.findall(r'<(?:Key|Prefix)>(.*?)</(?:Key|Prefix)>',t),flush=True)
with ThreadPoolExecutor(max_workers=10) as p:
 list(p.map(meta,['HIP','ITG','LEC','MTG']))
 list(p.map(keys,['','MTG/','MTG/RNAseq/','Metadata','metadata','HIP/RNAseq/']))
