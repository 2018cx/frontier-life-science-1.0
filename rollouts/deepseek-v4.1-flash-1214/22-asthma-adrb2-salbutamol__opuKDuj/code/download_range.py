import net,requests,sys,os,time,concurrent.futures
url,path=sys.argv[1:3]
chunk=int(sys.argv[3]) if len(sys.argv)>3 else 500000
s=requests.Session()
for _ in range(30):
 h=s.head(url,timeout=30,allow_redirects=True)
 if h.status_code==200 and 'Content-Length' in h.headers: break
 time.sleep(2)
siz=int(h.headers['Content-Length']); print('size',siz,flush=True)
ranges=[(a,min(a+chunk-1,siz-1)) for a in range(0,siz,chunk)]
def get_one(x):
 a,b=x
 for k in range(20):
  try:
   r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=(15,90))
   if r.status_code==206 and len(r.content)==b-a+1: return a,r.content
   el=['503','404','500'].count(str(r.status_code))
  except Exception as e: pass
  time.sleep(min(2+k,8))
 raise RuntimeError(f'failed {a}-{b}')
chunks={}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 futs={ex.submit(get_one,x):x for x in ranges}
 for j,f in enumerate(concurrent.futures.as_completed(futs)):
  a,data=f.result(); chunks[a]=data; print(j+1,'/',len(ranges),a,len(data),flush=True)
with open(path,'wb') as o:
 for a in sorted(chunks): o.write(chunks[a])
print('wrote',path,os.path.getsize(path),flush=True)
