#!/usr/bin/env python3
"""GTEx v8 CACNA1C eQTLs for a fixed GRCh37 region around all BP credible sets."""
import json,subprocess,time,pathlib,sys,pandas as pd
root=pathlib.Path('/app/analysis/data'); outdir=root/'gtex_dynamic_cacna1c_region'; outdir.mkdir(exist_ok=True)
m=pd.read_csv(root/'gwas_CACNA1C_gtex_variant_map.tsv',sep='\t')
m=m[(m.pos19>=2170244)&(m.pos19<=2773697)]
variants=m.gtex_variant_id.tolist(); tissues=['Artery_Aorta','Artery_Tibial']; gene='ENSG00000151067.21'
url='https://gtexportal.org/api/v2/association/dyneqtl?datasetId=gtex_v8'
def request(body,label):
 bp=outdir/f'{label}_request.json'; op=outdir/f'{label}_response.json'; json.dump(body,open(bp,'w'))
 for attempt in range(8):
  subprocess.run(['/app/analysis/code/curl_doh.sh','--max-time','120',url,'-H','Content-Type: application/json','--data-binary',f'@{bp}','-o',str(op)],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
  try:
   x=json.load(open(op))
   if 'data' in x and 'errors' in x: return x['data'],x['errors']
  except Exception: pass
  time.sleep(min(8,1+attempt))
 return None
def fetch(body,label):
 x=request(body,label)
 if x is not None: return x
 if len(body)==1: print('FAILED SINGLE',label,body[0]['variantId'],flush=True); return [],['request_failed']
 mid=len(body)//2; a,ea=fetch(body[:mid],label+'L'); b,eb=fetch(body[mid:],label+'R'); return a+b,ea+eb
for tissue in tissues:
 data=[];errors=[]
 for start in range(0,len(variants),20):
  body=[{'variantId':v,'gencodeId':gene,'tissueSiteDetailId':tissue} for v in variants[start:start+20]]
  d,e=fetch(body,f'{tissue}_{start}')
  data+=d;errors+=e
  print(tissue,start+len(body),'/',len(variants),'data',len(d),'errors',len(e),flush=True)
 json.dump({'data':data,'errors':errors,'region_hg19':[2170244,2773697]},open(outdir/f'{tissue}_all.json','w'))
 print('DONE',tissue,len(data),len(errors),flush=True)
