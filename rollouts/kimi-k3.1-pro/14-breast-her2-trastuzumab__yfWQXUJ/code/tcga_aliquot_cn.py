import json,requests,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
rna=json.loads(Path('/app/analysis/tcga_rna_sample_aliquot_map.json').read_text())
by={m['case_uuid']:m['case']for m in rna}
meta=[]
for p in Path('/app/analysis').glob('tcga_cn_metadata_allpart*.json'):
 for h in json.loads(p.read_text()):
  case=h['cases'][0];samples=list({s['submitter_id']:s['sample_type']for s in case['samples']});meta.append({'file_id':h['file_id'],'file_size':h['file_size'],'file_md5':None,'case':case['submitter_id'],'case_uuid':case.get('case_id'),'samples':samples,'md5_expected':h.get('md5sum'),'file_name':h['file_name']})
Path('/app/analysis/tcga_cn_dictionary.json').write_text(json.dumps(meta,indent=2))
print('CNfiles',len(meta),'unique',len({m['file_id']for m in meta}),'caseMapped',sum(m['case_uuid']in by for m in meta),flush=True)
def cm(h):
 for tr in range(15):
  try:
   params={'filters':json.dumps({'op':'in','content':{'field':'file_id','value':[h['file_id']]}}),'expand':'associated_entities','fields':'file_id,file_size,md5sum,associated_entities.entity_id','size':'1'}
   r=requests.get('https://api.gdc.cancer.gov/files',params=params,timeout=(15,40))
   if r.status_code==200 and r.json()['data']['hits']:
    j=r.json()['data']['hits'][0];p=Path('/app/analysis/tcga_cn_associated_entities')/(h['file_id']+'.json');p.parent.mkdir(exist_ok=True);p.write_text(json.dumps(j));return 'OK'
  except Exception as e:pass
  time.sleep(.05)
 print('FAIL',h['file_id'],flush=True);return 'FAIL'
with ThreadPoolExecutor(max_workers=8)as ex:
 for i,res in enumerate(ex.map(cm,meta)):
  if i%100==0:print(i,res,flush=True)
print('entity saved',len(list(Path('/app/analysis/tcga_cn_associated_entities').glob('*.json'))),flush=True)
