import requests,sys,os,concurrent.futures as cf,pathlib,time
raw=pathlib.Path('/app/data/raw');raw.mkdir(exist_ok=True,parents=True)
def one(x):
 f,u=x.split(None,1); t=raw/f; head=f.startswith('?');s=time.time()
 try:
  if not head and t.exists(): return (f,t.stat().st_size,'cached')
  with requests.get(u,stream=True,timeout=40) as r:
   if not r.ok: return (f,r.status_code,r.headers.get('x-mitmproxy-blocked-reason'),next(r.iter_content(100),''))
   if head: return (f, r.status_code,r.headers.get('Content-Length'),r.headers.get('Content-Range'),next(r.iter_content(65),''))
   with open(str(t)+'.part','wb') as out:
    for d in r.iter_content(1024*256):out.write(d)
   os.rename(str(t)+'.part',t)
   with open('logs/sources.tsv','a') as o:print(f,u,t.stat().st_size,sep='\t',file=o)
   return (f,r.status_code,t.stat().st_size,round(time.time()-s,2))
 except Exception as e:return (f,str(e)[:180])
def run(inp,n=10):
 with cf.ThreadPoolExecutor(n) as ex:
  futures=[ex.submit(one,x.strip()) for x in inp if x.strip() and not x.startswith('#')]
  for j in cf.as_completed(futures):print(*j.result(),flush=True)
if __name__=='__main__':run(sys.stdin)
