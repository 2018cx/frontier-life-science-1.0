import sys,json,time
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
ids=json.load(open(sys.argv[1]));out=sys.argv[2]
res={}
for i in range(0,len(ids),500):
 chunk=ids[i:i+500]
 for a in range(6):
  try:
   r=requests.post('https://rest.ensembl.org/lookup/id',json={'ids':chunk},headers={'Content-Type':'application/json','Accept':'application/json'},timeout=180)
   r.raise_for_status();res.update(r.json());break
  except Exception as e: print(type(e).__name__,str(e)[:200]);time.sleep(2+a)
 print('batch',i,len(chunk),'total',len(res),flush=True)
json.dump(res,open(out,'w'),indent=1)
