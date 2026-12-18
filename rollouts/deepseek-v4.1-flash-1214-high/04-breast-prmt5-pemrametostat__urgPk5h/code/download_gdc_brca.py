import requests, json, pathlib, concurrent.futures, time, sys
out=pathlib.Path('/app/analysis/data/gdc'); out.mkdir(parents=True,exist_ok=True)
f={'op':'and','content':[
 {'op':'=','content':{'field':'cases.project.project_id','value':'TCGA-BRCA'}},
 {'op':'=','content':{'field':'data_category','value':'Transcriptome Profiling'}},
 {'op':'=','content':{'field':'data_type','value':'Gene Expression Quantification'}},
 {'op':'=','content':{'field':'analysis.workflow_type','value':'STAR - Counts'}}]}
r=requests.post('https://api.gdc.cancer.gov/files',json={'filters':f,'fields':'file_id,file_name,file_size,cases.submitter_id,cases.samples.sample_type,cases.samples.submitter_id','size':2000},timeout=60)
r.raise_for_status(); hits=r.json()['data']['hits']
json.dump(hits,open(out/'manifest.json','w'))
print('hits',len(hits),sum(h['file_size'] for h in hits),flush=True)
def dl(h):
 p=out/(h['id']+'.tsv')
 if p.exists() and p.stat().st_size==h['file_size']: return h['id'],p.stat().st_size
 for attempt in range(5):
  try:
   with requests.get(f"https://api.gdc.cancer.gov/data/{h['id']}",stream=True,timeout=120) as rr:
    rr.raise_for_status()
    with open(p,'wb') as fh:
     for ch in rr.iter_content(1024*1024): fh.write(ch)
   if p.stat().st_size==h['file_size']: return h['id'],p.stat().st_size
  except Exception as e:
   print('retry',h['id'],attempt,repr(e),flush=True); time.sleep(2**attempt)
 return h['id'],-1
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
 for i,res in enumerate(ex.map(dl,hits)):
  if i%50==0 or res[1]<0: print(i,res,flush=True)
