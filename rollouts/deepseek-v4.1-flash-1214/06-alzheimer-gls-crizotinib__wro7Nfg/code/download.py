import sys,requests,net,time,os
url,out=sys.argv[1:3]
r=requests.get(url,stream=True,timeout=(30,120));r.raise_for_status()
n=0;t=time.time()
with open(out,'wb') as f:
 for chunk in r.iter_content(1024*1024):
  if chunk:f.write(chunk);n+=len(chunk)
print(out,n,round(n/(time.time()-t)/1e6,2),'MB/s')
