import sys,json,time
sys.path.insert(0,'/app/analysis'); import netutil
base='https://storage.googleapis.com/storage/v1/b/finngen-public-data-r11/o'
params={'prefix':'summary_stats/finngen_R11_','maxResults':1000,'fields':'items(name,size,md5Hash),nextPageToken'}
token=None; rows=[]
for page in range(20):
 p=dict(params)
 if token: p['pageToken']=token
 r=netutil.get(base,params=p,timeout=180); print('page',page,r.status_code,len(r.content))
 j=r.json(); rows+=j.get('items',[]); token=j.get('nextPageToken')
 if not token: break
print('objects',len(rows))
open('/app/analysis/finngen_r11_summary_objects.json','w').write(json.dumps(rows,indent=1))
for x in rows:
 if any(k in x['name'].upper() for k in ['ANGIO','HEREDIT','BRADYKIN','KALLIK']): print(x)
