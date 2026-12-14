import json,requests,os,time
from concurrent.futures import ThreadPoolExecutor,as_completed
acc='E-GEOD-34499'; j=json.load(open(f'/app/data/{acc}_biostudies.json')); files=[]
def walk(x):
 if isinstance(x,dict):
  if x.get('type')=='file':
   a={z['name']:z.get('value') for z in x.get('attributes',[])}
   if a.get('Description')=='Processed Data' or a.get('Type')=='SDRF File': files.append(x['path'])
  for v in x.values(): walk(v)
 elif isinstance(x,list):
  for v in x: walk(v)
walk(j); os.makedirs('/app/data/mesothelial_array',exist_ok=True)
def get(name):
 path='/app/data/mesothelial_array/'+name
 if os.path.exists(path) and os.path.getsize(path)>1000: return name,'cached',os.path.getsize(path)
 for attempt in range(6):
  for base in [f'https://www.ebi.ac.uk/biostudies/files/{acc}/{name}',f'https://www.ebi.ac.uk/arrayexpress/files/{acc}/{name}']:
   try:
    r=requests.get(base,timeout=180)
    if r.status_code==200 and len(r.content)>1000:
     open(path,'wb').write(r.content); return name,base,len(r.content)
   except Exception: pass
  time.sleep(2**attempt)
 raise RuntimeError(name)
with ThreadPoolExecutor(max_workers=4) as ex:
 futs=[ex.submit(get,n) for n in files]
 for f in as_completed(futs): print(*f.result(),flush=True)
