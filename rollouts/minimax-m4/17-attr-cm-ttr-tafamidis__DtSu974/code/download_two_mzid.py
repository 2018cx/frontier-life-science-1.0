import sys,requests,os,time
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
for fn in ['F022014.mzid','F021964.mzid']:
 u='http://ftp.pride.ebi.ac.uk/pride/data/archive/2021/12/PXD027747/'+fn
 out='/app/data/raw/pride/PXD027747/'+fn
 for a in range(10):
  try:
   r=requests.get(u,timeout=120);print(fn,a,r.status_code,len(r.content))
   if r.status_code==200 and len(r.content)>1000:open(out,'wb').write(r.content);break
  except Exception as e:print('err',e)
  time.sleep(5)
