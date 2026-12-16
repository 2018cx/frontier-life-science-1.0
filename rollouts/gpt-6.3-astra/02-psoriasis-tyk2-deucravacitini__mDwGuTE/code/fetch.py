import requests,concurrent.futures as cf,sys,os
def get(pair):
 k,u=pair
 try:
  r=requests.get(u,timeout=35,stream=True);print(k,r.status_code,r.headers.get('content-length'),flush=True)
  if r.ok:
   with open(k,'wb') as f:
    for b in r.iter_content(262144):f.write(b)
   print(k,os.stat(k).st_size,open(k,'rb').read(70),flush=True)
 except Exception as e:print(k,e)
def run(d):
 with cf.ThreadPoolExecutor(12) as ex:list(ex.map(get,d.items()))
if __name__=='__main__':run(dict(zip(sys.argv[1::2],sys.argv[2::2])))
