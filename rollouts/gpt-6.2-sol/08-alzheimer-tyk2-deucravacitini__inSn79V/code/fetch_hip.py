import requests, re, os
from concurrent.futures import ThreadPoolExecutor
b='https://sea-ad-single-cell-profiling.s3.amazonaws.com/'
def fetch(k,out):
 if os.path.exists(out): return
 with requests.get(b+k,stream=True,timeout=90) as r:
  r.raise_for_status(); print(k,r.headers.get('Content-Length'),flush=True)
  with open(out+'.part','wb') as f:
   for c in r.iter_content(2**20): f.write(c)
 os.rename(out+'.part',out); print('done',out,flush=True)
with ThreadPoolExecutor(max_workers=3) as p:
 js=[p.submit(fetch,k,f'data/{k.split("/")[-1]}') for k in ['HIP/RNAseq/SEAAD_HIP_RNAseq_final-nuclei.2026-06-22.h5ad','HIP/RNAseq/donors_objects/H19.33.004_SEAAD_HIP_RNAseq_final-nuclei.2026-06-22.h5ad','README.md']]
 for j in js: j.result()
