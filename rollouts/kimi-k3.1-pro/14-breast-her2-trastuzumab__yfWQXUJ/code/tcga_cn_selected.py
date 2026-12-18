import json,requests,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
base=Path('/app/analysis/sample_metadata');maps=[]
for p in base.glob('*.json'):
 h=json.loads(p.read_text());cs=h['cases'][0]
 for s in cs['samples']:
  if s.get('sample_type') not in ['Primary Tumor','Solid Tissue Normal']:continue
  aliq=[a for po in s.get('portions',[]) for an in po.get('analytes',[]) for a in an.get('aliquots',[]) if an.get('analyte_type')=='RNA']
  maps.append({'file_id':h['file_id'],'case':cs['submitter_id'],'case_uuid':cs['case_id'],'sample':s['submitter_id'],'sample_type':s['sample_type'],'rna_aliquots':[a['aliquot_id']for a in aliq],'rna_barcodes':[a['submitter_id']for a in aliq],'rna_entities':[{'aliquot':a['aliquot_id'],'nbase':8}for a in aliq]})
Path('/app/analysis/tcga_rna_sample_aliquot_map.json').write_text(json.dumps(maps,indent=2))
print('metadata_maps',len(maps),'first',maps[:1],flush=True)
for group in range(0,len(maps),100):
 grp=maps[group:group+100];filt={'op':'and','content':[{'op':'in','content':{'field':'cases.samples.sample_id','value':[]}},{'op':'in','content':{'field':'files.data_type','value':['Masked Copy Number Segment']}},{'op':'in','content':{'field':'analysis.workflow_type','value':['DNAcopy']}}]}
 # sample_id filtering does not apply on cases; fetch and validate locally.
 cases_h=list({h['case']for h in grp});filt['content'][0]={'op':'in','content':{'field':'cases.submitter_id','value':cases_h}}
 p={'filters':json.dumps(filt),'size':'800','fields':'file_id,file_name,file_size,cases.case_id,cases.submitter_id,cases.samples.sample_id,cases.samples.submitter_id,cases.samples.sample_type'}
 o=None
 for tr in range(8):
  try:
   r=requests.get('https://api.gdc.cancer.gov/files',params=p,timeout=(20,50));
   if r.status_code==200 and 'data'in r.json():o=r.json()['data']['hits'];break
   print('bad',r.status_code,flush=True)
  except Exception as e:print('retry',group,str(e)[:100],flush=True)
  time.sleep(.2)
 if o is None:raise RuntimeError('metadata failed')
 Path(f'/app/analysis/tcga_cn_metadata_part{group}.json').write_text(json.dumps(o))
 print('part',group,'files',len(o),flush=True)
 def dl(h):
  p=Path('/app/data/tcga_cn')/(h['file_id']+'.txt');p.parent.mkdir(exist_ok=True)
  if p.exists() and p.stat().st_size==h['file_size']:return 'cached'
  for tr in range(6):
   try:
    r=requests.get('https://api.gdc.cancer.gov/data/'+h['file_id'],timeout=(20,150))
    if r.status_code==200 and len(r.content)==h['file_size']:
     p.write_bytes(r.content);return 'ok'
   except Exception:pass
   time.sleep(.1)
  return 'FAIL'
 with ThreadPoolExecutor(max_workers=8)as ex:res=list(ex.map(dl,o));print('downloads',group,len(res),'complete',sum(x!='FAIL'for x in res),'failed',sum(x=='FAIL'for x in res),flush=True)
print('FINISHED',flush=True)
