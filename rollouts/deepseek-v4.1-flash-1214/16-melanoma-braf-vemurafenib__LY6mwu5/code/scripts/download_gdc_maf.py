import sys,json,requests,hashlib,os
from concurrent.futures import ThreadPoolExecutor, as_completed
sys.path.insert(0,'/app/analysis');import net;net.install()
base='https://api.gdc.cancer.gov'
for project in sys.argv[1:]:
 filt={"filters":{"op":"and","content":[
  {"op":"in","content":{"field":"cases.project.project_id","value":[project]}},
  {"op":"in","content":{"field":"data_category","value":["Simple Nucleotide Variation"]}},
  {"op":"in","content":{"field":"data_type","value":["Masked Somatic Mutation"]}},
  {"op":"in","content":{"field":"access","value":["open"]}}]},
  "fields":"file_id,file_name,md5sum,file_size","format":"JSON","size":"1000"}
 r=requests.post(base+'/files',json=filt,timeout=60);r.raise_for_status();hits=r.json()['data']['hits']
 d=f'/app/analysis/data/gdc_{project}';os.makedirs(d,exist_ok=True)
 manifest=[]; jobs=[]
 for h in hits:
  out=f'{d}/{h["file_id"]}.maf.gz'; expected=h.get('md5sum')
  if not os.path.exists(out) or (expected and hashlib.md5(open(out,'rb').read()).hexdigest()!=expected): jobs.append((h,out))
 def one(job):
  h,out=job
  rr=requests.get(base+'/data/'+h['file_id'],timeout=180);rr.raise_for_status()
  if h.get('md5sum') and hashlib.md5(rr.content).hexdigest()!=h['md5sum']:raise RuntimeError('md5 mismatch '+h['file_id'])
  open(out,'wb').write(rr.content)
 with ThreadPoolExecutor(max_workers=8) as ex:
  fs={ex.submit(one,j):j[0]['file_id'] for j in jobs}
  for i,f in enumerate(as_completed(fs),1):
   f.result()
   if i%50==0 or i==len(fs):print(project,'completed',i,'/',len(fs),flush=True)
 for h in hits: manifest.append({'path':f'{d}/{h["file_id"]}.maf.gz',**h})
 json.dump(manifest,open(f'{d}/manifest.json','w'),indent=2)
 print(project,'downloaded',len(hits),'files',sum(os.path.getsize(x['path']) for x in manifest),'bytes')
