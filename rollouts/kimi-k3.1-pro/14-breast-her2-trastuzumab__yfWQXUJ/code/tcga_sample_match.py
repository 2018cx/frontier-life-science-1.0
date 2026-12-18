import requests,json,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
rna=json.load(open('/app/data/tcga/expression_file_index.json'))
# Pre-sampled precisely the previously extracted tumors' first 250 aliquot IDs plus every top-expressor if already present later.
rna=[h for h in rna if h['data_format']=='TSV' and any(s.get('sample_type') in ['Primary Tumor','Solid Tissue Normal'] for s in h['cases'][0]['samples'])]
def single(h):
 p=Path('/app/analysis/sample_metadata')/(h['file_id']+'.json');p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():return h['file_id']
 for att in range(10):
  try:
   params={'filters':json.dumps({'op':'in','content':{'field':'file_id','value':[h['file_id']]}}),'expand':'cases,cases.samples,cases.samples.portions,cases.samples.portions.analytes,cases.samples.portions.analytes.aliquots','size':'1'}
   r=requests.get('https://api.gdc.cancer.gov/files',params=params,timeout=(20,45))
   if r.status_code==200 and r.json().get('data',{}).get('hits'):
    o=r.json()['data']['hits'][0];p.write_text(json.dumps(o)); return (h['file_id'],'saved')
   print(h['file_id'],'bad',r.status_code,flush=True)
  except Exception as e:print('retry',h['file_id'],str(e)[:100],flush=True)
  time.sleep(.2)
 return (h['file_id'],'FAILED')
with ThreadPoolExecutor(max_workers=8) as ex:
 for i,r in enumerate(ex.map(single,rna)):
  if i%40==0:print(i,r,flush=True)
print('saved',len(list(Path('/app/analysis/sample_metadata').glob('*.json'))),flush=True)
