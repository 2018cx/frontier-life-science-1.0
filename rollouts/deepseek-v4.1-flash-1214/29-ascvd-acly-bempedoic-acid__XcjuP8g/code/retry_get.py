import sys,requests,time; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
def get(u,out=None):
 for i in range(6):
  try:
   r=requests.get(u,timeout=60,headers={'User-Agent':'research-data-client/1.0'})
   print(i,r.status_code,len(r.content),u)
   if r.status_code==200:
    if out: open(out,'wb').write(r.content)
    return r
  except Exception as e: print(i,type(e).__name__,u)
  time.sleep(2)
for u in sys.argv[1:]:
 r=get(u)
 if r is not None: print(r.text[:2000])
