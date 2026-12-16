from concurrent.futures import ThreadPoolExecutor
import requests, os
b='https://sea-ad-single-cell-profiling.s3.amazonaws.com/Multiregion_2026/pseudobulk_objects/'
def fetch(ct):
 url=b+f'SEAAD_{ct}_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad'
 path=f'data/{ct}.h5ad'
 if os.path.exists(path): return
 with requests.get(url,stream=True,timeout=40) as r:
  r.raise_for_status(); print(ct,r.headers.get('Content-Length'),flush=True)
  with open(path+'.part','wb') as f:
   for c in r.iter_content(2**18): f.write(c)
 os.rename(path+'.part',path); print('done',ct,flush=True)
with ThreadPoolExecutor(max_workers=7) as p:
 list(p.map(fetch,['Immune','Astrocyte','Sub-CA1','CA2-4','Endothelial','Oligodendrocyte']))
