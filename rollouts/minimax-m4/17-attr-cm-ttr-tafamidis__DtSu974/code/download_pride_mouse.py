import sys,requests,json,os,time
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
os.makedirs('/app/data/raw/pride/PXD027747',exist_ok=True)
r=requests.get('https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD027747/files',timeout=180); d=r.json()
s=requests.Session(); s.headers.update({'User-Agent':'Mozilla/5.0'})
for x in d:
 fn=x['fileName']
 if fn.endswith(('.mztab','.mzid')):
  loc=[p['value'] for p in x.get('publicFileLocations',[]) if p.get('name')=='FTP Protocol']
  if not loc: continue
  u=loc[0].replace('ftp://','http://')
  out='/app/data/raw/pride/PXD027747/'+fn
  if os.path.exists(out): continue
  for a in range(5):
   try:
    rr=s.get(u,timeout=180)
    if rr.status_code==200:
     open(out,'wb').write(rr.content); print(fn,len(rr.content)); break
   except Exception as e: print('err',fn,e)
   time.sleep(3)
