import requests, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
base='https://api.gdc.cancer.gov'
out=Path('/app/data/tcga');out.mkdir(parents=True,exist_ok=True)
filters={
 'op':'and','content':[
 {'op':'in','content':{'field':'cases.project.project_id','value':['TCGA-BRCA']}},
 {'op':'in','content':{'field':'files.data_category','value':['Transcriptome Profiling']}},
 {'op':'in','content':{'field':'files.data_type','value':['Gene Expression Quantification']}},
 {'op':'in','content':{'field':'files.access','value':['open']}}]}
p={'filters':json.dumps(filters),'fields':'file_id,file_name,file_size,data_format,data_type,analysis.workflow_type,cases.samples.sample_type,cases.samples.sample_id','size':'2000'}
r=requests.get(base+'/files',params=p,timeout=120);print('index',r.status_code,len(r.content),flush=True);r.raise_for_status();hits=r.json()['data']['hits'];print('records',len(hits),flush=True)
for h in hits[:5]:print(json.dumps(h)[:900],flush=True)
with open(out/'expression_file_index.json','w') as f:json.dump(hits,f,indent=2)
chosen=[]
for h in hits:
 if h['data_format']=='TSV' and any(s.get('sample_type') in ['Primary Tumor','Solid Tissue Normal'] for s in h['cases'][0].get('samples',[])):
  chosen.append(h)
print('chosen',len(chosen),flush=True)
def dl(h):
 fid=h['file_id'];p=out/(fid+'.tsv')
 if p.exists():return fid,'exists'
 try:
  r=requests.get(base+'/data/'+fid,timeout=90)
  if r.status_code==200 and len(r.content)>1000:
   p.write_bytes(r.content);return fid,len(r.content)
  return fid,r.status_code
 except Exception as e:return fid,str(e)
with ThreadPoolExecutor(max_workers=16) as ex:
 for i,res in enumerate(ex.map(dl,chosen)):
  if i%100==0:print(i,res,flush=True)
print('done',len(chosen),flush=True)
