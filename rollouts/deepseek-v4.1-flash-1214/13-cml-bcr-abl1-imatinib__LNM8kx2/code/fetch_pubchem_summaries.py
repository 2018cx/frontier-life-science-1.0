from net import requests
import json,time,concurrent.futures,os
a=json.load(open('imatinib_aids.json'))['InformationList']['Information'][0]['AID']
out=[]
def one(chunk):
 u='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+','.join(map(str,chunk))+'/summary/JSON'
 for j in range(4):
  try:
   r=requests.get(u,timeout=90)
   if r.status_code==200:return r.json()['AssaySummaries']['AssaySummary']
  except Exception: pass
  time.sleep(1+j)
 return []
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
 for x in ex.map(one,[a[i:i+100] for i in range(0,len(a),100)]): out.extend(x)
with open('pubchem_summaries.jsonl','w') as f:
 for x in out: f.write(json.dumps(x)+'\n')
print('requested',len(a),'summaries',len(out))
