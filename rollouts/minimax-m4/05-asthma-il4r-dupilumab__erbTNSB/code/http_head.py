import sys,time
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
for u in sys.argv[1:]:
 for i in range(4):
  try:
   r=requests.head(u,timeout=60,allow_redirects=True); print(r.status_code,r.headers.get('content-length'),r.headers.get('content-type'),u);break
  except Exception as e: print(type(e).__name__,str(e)[:100],u);time.sleep(2)
