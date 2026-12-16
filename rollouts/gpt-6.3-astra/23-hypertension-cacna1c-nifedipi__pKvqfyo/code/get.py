import requests,sys,concurrent.futures as cf,os
def get(pair):
 name,url=pair.split('=',1)
 try:
  r=requests.get(url,timeout=40,stream=True);print(name,r.status_code,r.headers.get('Content-Length'),next(r.iter_content(0)) if False else '',flush=True)
  if r.ok:
   with open(name,'wb') as f:
    for b in r.iter_content(262144):f.write(b)
  else:print(name,r.text[:130])
 except Exception as e:print(name,e)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(10) as p:list(p.map(get,sys.argv[1:]))
