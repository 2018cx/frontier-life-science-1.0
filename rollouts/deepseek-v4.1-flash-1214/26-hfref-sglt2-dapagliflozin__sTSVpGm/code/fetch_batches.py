#!/usr/bin/env python3
import sys,os,time
sys.path.insert(0,'/app/analysis'); import dnsfix; dnsfix.install()
import requests
from pathlib import Path
out=Path('/app/data/raw'); (out/'gtex_v10_tpm').mkdir(exist_ok=True)
# 8 key tissues, metadata, and v8 median
items=[]
base10='https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/tpms-by-tissue/'
for t in ['heart_left_ventricle','heart_atrial_appendage','kidney_cortex','kidney_medulla','liver','small_intestine_terminal_ileum','muscle_skeletal','artery_aorta']:
 items.append((f'{base10}gene_tpm_v10_{t}.gct.gz',out/'gtex_v10_tpm'/f'{t}.gct.gz'))
items.append(('https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz',out/'gtex_v10_median_tpm.gct.gz'))
items.append(('https://storage.googleapis.com/adult-gtex/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt',out/'gtex_v10_sample_attrs.txt'))
for i,(url,path) in enumerate(items):
 if path.exists() and path.stat().st_size>1000: print('SKIP',path); continue
 t=time.time()
 for attempt in range(3):
  try:
   with requests.get(url,stream=True,timeout=(15,60)) as r:
    print(r.status_code,r.headers.get('content-length'),path.name,flush=True); r.raise_for_status()
    with open(path,'wb') as f:
     for c in r.iter_content(1024*1024): f.write(c)
   print('DONE',path.stat().st_size,round(time.time()-t,1),flush=True); break
  except Exception as e: print('FAIL',path.name,type(e).__name__,e,flush=True)
