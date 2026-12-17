from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,requests, time, sys
root=Path('/app/analysis/raw'); d=root/'lincs';d.mkdir(exist_ok=True)
base='https://maayanlab.cloud/sigcom-lincs/metadata-api/signatures'
def query(w,limit=250):
 out=[]
 while True:
  for i in range(4):
   try:
    r=requests.get(base,params={'filter':json.dumps({'limit':limit,'skip':len(out),'where':w,'order':'id ASC'},separators=(',',':'))},timeout=35); r.raise_for_status(); a=r.json(); break
   except Exception as e:
    if i==3:raise
    time.sleep(i+1)
  out.extend(a)
  if len(a)<limit: return out

def fetch(a):
 m=a['meta']; dest=d/(a['id']+'.tsv')
 if dest.exists():return True
 for i in range(3):
  try:
   r=requests.get(m['persistent_id'],timeout=25);r.raise_for_status()
   if 'sha256' in m and hashlib.sha256(r.content).hexdigest()!=m['sha256']:raise ValueError((m['persistent_id'],'checksum mismatch'))
   dest.write_bytes(r.content);return True
  except Exception as e:
   if i==2: print('failed',m['persistent_id'],e,flush=True)
   time.sleep(i+1)
 return False
if __name__=='__main__':
 names=sys.argv[1:] or ['crizotinib','GLS','BPTES','telaglenastat','CB-839']
 from collections import Counter
 with ThreadPoolExecutor(6) as pool:
  for name, a in zip(names,pool.map(lambda x:query({'meta.pert_name':x}),names)):
   (d/(name+'.json')).write_text(json.dumps(a)); print(name,len(a),Counter((i['meta'].get('pert_type'),i['library']) for i in a),flush=True)
   print('downloaded',sum(pool.map(fetch,a)),flush=True)
