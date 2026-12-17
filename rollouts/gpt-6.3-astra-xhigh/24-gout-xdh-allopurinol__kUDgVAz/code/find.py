import requests,concurrent.futures,sys
from pathlib import Path
from urllib.parse import quote

def probe(u):
 try:
  with requests.get(u,stream=True,timeout=18) as r:
   head=next(r.iter_content(450),b''); print(r.status_code,u[:165],r.headers.get('Content-Length'),head[:225],flush=True)
 except Exception as e:print(u,str(e)[:90])
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(9) as pool:list(pool.map(probe,sys.argv[1:]))
