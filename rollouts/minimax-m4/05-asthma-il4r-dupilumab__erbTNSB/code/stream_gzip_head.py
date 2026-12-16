import sys,zlib
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
u=sys.argv[1]; n=int(sys.argv[2]) if len(sys.argv)>2 else 20
r=requests.get(u,stream=True,timeout=300,headers={'User-Agent':'IL4R-evidence-analysis/1.0'})
d=zlib.decompressobj(16+zlib.MAX_WBITS); buf=b''
for chunk in r.iter_content(1024*1024):
 buf+=d.decompress(chunk)
 lines=buf.split(b'\n')
 if len(lines)>n:
  for x in lines[:n]: print(x.decode())
  break
r.close()
