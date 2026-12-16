import sys,json
sys.path.insert(0,'/app/analysis/scripts');import netfetch,requests
for endpoint,body in [('/api/v1/experiments/search',{'text':'TYK2'}),('/api/v1/score-sets/search',{'text':'TYK2','limit':100}),('/api/v1/target-genes/search',{'text':'TYK2'})]:
 r=requests.post('https://api.mavedb.org'+endpoint,json=body,timeout=120)
 print(endpoint,r.status_code,r.text[:20000])
