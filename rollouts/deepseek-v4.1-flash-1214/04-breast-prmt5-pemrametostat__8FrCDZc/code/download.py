import sys,os,time
sys.path.insert(0,'/app/analysis');import netget,requests
src,dst=sys.argv[1],sys.argv[2]
os.makedirs(os.path.dirname(dst),exist_ok=True)
t=time.time();n=0
with requests.get(src,stream=True,timeout=(30,120)) as r:
 r.raise_for_status()
 with open(dst+'.part','wb') as f:
  for chunk in r.iter_content(4*1024*1024):
   if chunk:f.write(chunk);n+=len(chunk)
os.rename(dst+'.part',dst)
print(dst,n,round(time.time()-t,1),'s',round(n/1e6/(time.time()-t),1),'MB/s')
