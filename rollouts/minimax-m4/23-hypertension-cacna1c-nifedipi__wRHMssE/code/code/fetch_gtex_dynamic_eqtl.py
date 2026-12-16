#!/usr/bin/env python3
"""Bulk-calculate GTEx v8 CACNA1C eQTLs for mapped GWAS SNPs (bounded parallel batches)."""
import json, subprocess, time, pathlib, sys, concurrent.futures as cf
root=pathlib.Path('/app/analysis/data')
outdir=root/'gtex_dynamic_cacna1c_parallel'; outdir.mkdir(exist_ok=True)
variants=[x.split('\t')[-1] for x in open(root/'gwas_CACNA1C_gtex_variant_map.tsv').read().splitlines()[1:]]
tissues=['Artery_Aorta','Artery_Tibial']
gene='ENSG00000151067.21'; batch=50
url='https://gtexportal.org/api/v2/association/dyneqtl?datasetId=gtex_v8'
def fetch(args):
 tissue,start,body=args
 bp=outdir/f'{tissue}_{start}_request.json'; op=outdir/f'{tissue}_{start}_response.json'
 json.dump(body,open(bp,'w'))
 for attempt in range(30):
  try:
   old=json.load(open(op))
   if 'data' in old and 'errors' in old: return start,old['data'],old['errors']
  except Exception: pass
  subprocess.run(['/app/analysis/code/curl_doh.sh','--max-time','180',url,'-H','Content-Type: application/json','--data-binary',f'@{bp}','-o',str(op)],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
  try:
   x=json.load(open(op))
   if 'data' in x and 'errors' in x: return start,x['data'],x['errors']
  except Exception: pass
  time.sleep(min(15,1+attempt))
 raise RuntimeError((tissue,start))
for tissue in tissues:
 jobs=[]
 for start in range(0,len(variants),batch):
  body=[{'variantId':v,'gencodeId':gene,'tissueSiteDetailId':tissue} for v in variants[start:start+batch]]
  jobs.append((tissue,start,body))
 data=[];errors=[]
 with cf.ThreadPoolExecutor(max_workers=2) as ex:
  for n,(start,d,e) in enumerate(ex.map(fetch,jobs),1):
   data+=d;errors+=e
   if n%10==0: print(tissue,n,'/',len(jobs),'variants',start+batch,'data',len(data),'errors',len(errors),flush=True)
 json.dump({'data':data,'errors':errors},open(outdir/f'{tissue}_all.json','w'))
 print('DONE',tissue,len(data),len(errors),flush=True)
