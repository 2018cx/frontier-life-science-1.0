import sys,time
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
u=sys.argv[1]; size=int(sys.argv[2]); n=int(sys.argv[3]) if len(sys.argv)>3 else 20
for i in range(n):
 off=size*i//n
 for attempt in range(8):
  try:
   r=requests.get(u,headers={'Range':f'bytes={off}-{off+131071}','User-Agent':'IL4R-evidence-analysis/1.0'},timeout=60)
   b=r.content; lines=b.split(b'\n')
   # arbitrary offsets begin mid-line: choose first complete line after a newline
   line=lines[1] if i==0 else lines[1]
   print(i,off,r.status_code,len(b),line.decode()[:200]);break
  except Exception as e: print('err',type(e).__name__,off);time.sleep(1)
