import sys
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
u=sys.argv[1]; start=int(sys.argv[2]); end=int(sys.argv[3])
for i in range(6):
 try:
  r=requests.get(u,headers={'Range':f'bytes={start}-{end}','User-Agent':'IL4R-evidence-analysis/1.0'},timeout=120)
  print(r.status_code,len(r.content),r.headers.get('content-range'));sys.stdout.buffer.write(r.content);break
 except Exception as e: print(type(e).__name__,e,file=sys.stderr)
