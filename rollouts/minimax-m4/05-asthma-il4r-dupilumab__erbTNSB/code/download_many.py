import sys,pathlib,time
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
outdir=pathlib.Path(sys.argv[1]);outdir.mkdir(parents=True,exist_ok=True)
for u in sys.argv[2:]:
 name=u.rsplit('/',1)[-1]
 for i in range(8):
  try:
   r=requests.get(u,timeout=180);r.raise_for_status();(outdir/name).write_bytes(r.content);print(name,len(r.content));break
  except Exception as e: print(name,type(e).__name__,str(e)[:120]);time.sleep(2)
