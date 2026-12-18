from pathlib import Path
import json,requests,time
from concurrent.futures import ThreadPoolExecutor
ids=[]
for p in Path('/app/analysis/tcga_cn_associated_entities').glob('*.json'):ids.append(json.load(open(p))['associated_entities'][0]['entity_id'])
def get(fid):
 p=Path('/app/analysis/aliquot_full_metadata')/(fid+'.json');p.parent.mkdir(exist_ok=True)
 if p.exists():return 'CACHED'
 for tr in range(12):
  try:
   filt={'op':'in','content':{'field':'samples.portions.analytes.aliquots.aliquot_id','value':[fid]}}
   params={'filters':json.dumps(filt),'fields':'case_id,submitter_id,samples.sample_id,samples.submitter_id,samples.sample_type','expand':'samples,samples.portions,samples.portions.analytes,samples.portions.analytes.aliquots','size':'1'}
   r=requests.get('https://api.gdc.cancer.gov/cases',params=params,timeout=(12,40))
   if r.ok and r.json().get('data',{}).get('hits'):
    p.write_text(json.dumps(r.json()['data']['hits'][0]));return 'OK'
  except Exception:pass
  time.sleep(.1)
 print('FAILED',fid,flush=True);return 'FAILED'
with ThreadPoolExecutor(max_workers=8)as ex:
 for i,res in enumerate(ex.map(get,ids)):
  if i%100==0:print(i,res,flush=True)
print('metadata N',len(list(Path('/app/analysis/aliquot_full_metadata').glob('*.json'))),flush=True)
# consolidate same tissue for masked tumor CN / exclude whole blood using actual aliquot sample identity.
cases_to_meta=[]
for m in json.loads(Path('/app/analysis/tcga_rna_sample_aliquot_map.json').read_text()):
 cases_to_meta.append((m['case'],m['file_id'],m['sample']))
print('RNA mappings',len(cases_to_meta),flush=True)
