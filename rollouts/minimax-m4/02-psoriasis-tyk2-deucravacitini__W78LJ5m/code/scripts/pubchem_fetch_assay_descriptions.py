import json,sys,time
sys.path.insert(0,'/app/analysis/scripts')
import netfetch,requests
ids=json.load(open('/app/analysis/raw/pubchem_134821691_aids.json'))['InformationList']['Information'][0]['AID']
out=[]
for i in range(0,len(ids),50):
 chunk=ids[i:i+50]
 url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+','.join(map(str,chunk))+'/description/JSON'
 for attempt in range(8):
  r=requests.get(url,timeout=180)
  if r.status_code==200: break
  time.sleep(2**attempt)
 else: raise RuntimeError((r.status_code,r.text[:300]))
 d=r.json()['PC_AssayContainer']
 out.extend(d)
 print(i,len(chunk),len(d),file=sys.stderr)
 time.sleep(1)
json.dump(out,open('/app/analysis/raw/pubchem_134821691_assay_descriptions.json','w'))
