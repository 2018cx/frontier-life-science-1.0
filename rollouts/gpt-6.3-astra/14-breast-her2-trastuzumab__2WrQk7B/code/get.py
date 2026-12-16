import requests,concurrent.futures as cf,sys,pathlib
def fetch(t):
 name,url=t.split(' ',1)
 try:
  with requests.get(url,stream=True,timeout=90) as r:
   print(name,r.status_code,r.headers.get('content-length'),flush=True)
   if r.ok:
    with open(name,'wb') as f:
     for b in r.iter_content(262144):f.write(b)
    print(name,pathlib.Path(name).stat().st_size,flush=True)
 except Exception as e: print(name,e)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(10) as e:list(e.map(fetch,open(sys.argv[1]).read().splitlines()))
