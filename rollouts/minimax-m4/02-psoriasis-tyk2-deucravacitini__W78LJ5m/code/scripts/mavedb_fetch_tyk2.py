import sys,json,time
sys.path.insert(0,'/app/analysis/scripts');import netfetch,requests
base='https://api.mavedb.org'
exp='urn:mavedb:00001270-a'
for name,url in [('experiment',f'{base}/api/v1/experiments/{exp}'),('score_sets',f'{base}/api/v1/experiments/{exp}/score-sets')]:
 r=requests.get(url,timeout=120); print(name,r.status_code,len(r.content),file=sys.stderr); r.raise_for_status()
 open(f'/app/analysis/raw/mavedb_{name}.json','wb').write(r.content)
 if name=='score_sets':
  d=r.json()
  for x in d:
   print(x.get('urn'),x.get('title'),x.get('shortDescription'),x.get('numVariants'),x.get('columns'))
