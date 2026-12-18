import requests,json,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
base=Path('/app/data/tcga_cn');base.mkdir(parents=True,exist_ok=True)
ids=[h['file_id'] for h in json.load(open('/app/data/tcga/expression_file_index.json')) if h['data_format']=='TSV' and any(s.get('sample_type') in ['Primary Tumor','Solid Tissue Normal'] for s in h['cases'][0]['samples'])]
filters={'op':'and','content':[{'op':'in','content':{'field':'file_id','value':ids}}]}
p={'filters':json.dumps(filters),'fields':'file_id,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type','size':'1500'}
for tr in range(6):
 try:
  r=requests.get('https://api.gdc.cancer.gov/files',params=p,timeout=40);print('RNA_META',r.status_code,len(r.content),flush=True);o=r.json()['data']['hits'];break
 except Exception as e:print(e,flush=True)
json.dump(o,open('/app/analysis/tcga_rna_case_metadata.json','w'))
cases={c['submitter_id'] for h in o for c in h['cases']};print('case N',len(cases),flush=True)
f={'op':'and','content':[{'op':'in','content':{'field':'cases.submitter_id','value':list(cases)}},{'op':'in','content':{'field':'files.data_type','value':['Masked Copy Number Segment']}},{'op':'in','content':{'field':'files.analysis.workflow_type','value':['DNAcopy']}}]}
p={'filters':json.dumps(f),'fields':'file_id,file_name,file_size,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type','size':'2000'}
r=requests.get('https://api.gdc.cancer.gov/files',params=p,timeout=50);print('CN_META',r.status_code,len(r.content),flush=True);hits=r.json()['data']['hits'];json.dump(hits,open('/app/analysis/tcga_cn_metadata.json','w'))
# retain first file per case, with tumour/normal matched samples where equally good.
by={}
for h in hits:by.setdefault(h['cases'][0]['submitter_id'],[]).append(h)
selected=[v[0] for v in by.values()];print('selected CN',len(selected),'total CN',len(hits),'sizes MB',sum(h['file_size']for h in selected)/1e6,flush=True)
def dl(h):
 p=base/(h['file_id']+'.txt')
 if p.exists()and p.stat().st_size==h['file_size']:return 'cached'
 for i in range(6):
  try:
   r=requests.get('https://api.gdc.cancer.gov/data/'+h['file_id'],timeout=(20,120))
   if r.status_code==200 and len(r.content)==h['file_size']:
    p.write_bytes(r.content);return 'ok'
  except Exception:pass
  time.sleep(.1)
 return 'FAIL'
with ThreadPoolExecutor(max_workers=8) as ex:
 for i,res in enumerate(ex.map(dl,selected)):
  if i%100==0:print('CN_DL',i,res,flush=True)
print('DONE downloads',sum(res=='ok' or res=='cached' for res in list(ThreadPoolExecutor(max_workers=8).map(dl,selected))),flush=True)
