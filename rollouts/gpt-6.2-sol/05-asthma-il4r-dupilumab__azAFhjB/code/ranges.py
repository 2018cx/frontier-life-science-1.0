import requests,concurrent.futures,re,time,pathlib
from requests.adapters import HTTPAdapter

def fetch_range(url,start,end,retries=12):
 for k in range(retries):
  try:
   with requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=(4,7),stream=True) as r:
    assert r.status_code==206,(r.status_code,r.reason)
    m=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',r.headers['Content-Range']); a,b,n=map(int,m.groups());assert a==start and b==min(end,n-1),(a,b,start,end)
    dat=r.content; assert len(dat)==b-a+1;return dat,n
  except Exception as e:
   if k==retries-1: raise RuntimeError((url,start,end,str(e))) from e
   time.sleep(.25+min(k/4,2))

def fetch_file(url,path,step=131072,workers=5):
 ini,n=fetch_range(url,0,step-1);print('range size',url,n,flush=True)
 with concurrent.futures.ThreadPoolExecutor(workers) as ex,open(path,'wb') as f:
  f.write(ini)
  for dat,_ in ex.map(lambda s:fetch_range(url,s,min(n-1,s+step-1)),range(step,n,step)):f.write(dat)
