import sys,json,time,os
sys.path.insert(0,'/app/analysis/scripts');import netfetch,requests
base='https://api.mavedb.org'
for exp in ['urn:mavedb:00001270-a','urn:mavedb:00001271-a']:
 r=requests.get(f'{base}/api/v1/experiments/{exp}/score-sets',timeout=180);r.raise_for_status()
 sets=r.json(); open(f'/app/analysis/raw/mavedb_{exp.split(":")[-1]}_score_sets.json','w').write(json.dumps(sets,indent=1))
 print(exp,len(sets))
 for s in sets:
  urn=s['urn']; out=f'/app/analysis/data/{urn.split(":")[-1]}_scores.csv'
  for attempt in range(6):
   rr=requests.get(f'{base}/api/v1/score-sets/{urn}/scores?start=0&limit=100000',timeout=300)
   if rr.status_code==200: break
   time.sleep(2**attempt)
  rr.raise_for_status();open(out,'wb').write(rr.content)
  print(urn,s['title'],s.get('numVariants'),len(rr.content),rr.headers.get('content-type'))
