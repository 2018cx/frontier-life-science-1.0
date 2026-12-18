import json,requests,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
maps=json.loads(Path('/app/analysis/tcga_rna_sample_aliquot_map.json').read_text())
byCase={}
for h in maps:byCase.setdefault(h['case'],[]).append(h)
print('metadata N',len(maps),'cases',len(byCase),flush=True)
for gi,caseList in enumerate([maps[i:i+100]for i in range(0,len(maps),100)]):
 filt={'op':'and','content':[{'op':'in','content':{'field':'cases.submitter_id','value':sorted({m['case']for m in caseList})}},{'op':'in','content':{'field':'files.data_type','value':['Masked Copy Number Segment']}},{'op':'in','content':{'field':'files.analysis.workflow_type','value':['DNAcopy']}}]}
 params={'filters':json.dumps(filt),'size':'800','fields':'file_id,file_name,file_size,cases.case_id,cases.submitter_id,cases.samples.sample_id,cases.samples.submitter_id,cases.samples.sample_type'}
 for attempt in range(15):
  try:
   r=requests.get('https://api.gdc.cancer.gov/files',params=params,timeout=(20,60))
   if r.status_code==200 and 'data'in r.json():hits=r.json()['data']['hits'];break
  except Exception as e:print('retry',gi,str(e)[:100],flush=True)
  time.sleep(.1)
 else:raise RuntimeError('failed metadata')
 Path('/app/analysis/tcga_cn_metadata_allpart%d.json'%gi).write_text(json.dumps(hits));print('G',gi,'metadata',len(hits),flush=True)
 def dl(h):
  p=Path('/app/data/tcga_cn')/(h['file_id']+'.txt')
  if p.exists() and p.stat().st_size==h['file_size']:return 'CACHED'
  for att in range(15):
   try:
    r=requests.get('https://api.gdc.cancer.gov/data/'+h['file_id'],timeout=(15,120))
    if r.status_code==200 and len(r.content)==h['file_size']:
     p.write_bytes(r.content);return 'OK'
   except Exception:pass
  print('FAILED',h['file_id'],flush=True);return 'FAILED'
 with ThreadPoolExecutor(max_workers=8)as ex:rs=list(ex.map(dl,hits));print('G',gi,'OK',rs.count('OK')+rs.count('CACHED'),'fail',rs.count('FAILED'),flush=True)
print('DONE',flush=True)
