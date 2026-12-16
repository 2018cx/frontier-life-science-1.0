import sys,json,time
sys.path.insert(0,'/app/analysis/scripts');import dns_bootstrap;dns_bootstrap.install()
import requests
A=json.load(open('/app/analysis/raw/cid_aids.dat'))['InformationList']['Information'][0]['AID']
out=[]
for i in range(0,len(A),50):
 u='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+','.join(map(str,A[i:i+50]))+'/summary/JSON'
 r=requests.get(u,timeout=60)
 if r.ok: out += r.json().get('AssaySummaries',{}).get('AssaySummary',[])
 else: print('batch err',i,r.status_code,r.text[:200])
 print(i,len(out))
json.dump(out,open('/app/analysis/raw/cid_all_assay_summaries.json','w'))
