import sys,tarfile
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
u=sys.argv[1]; n=int(sys.argv[2]) if len(sys.argv)>2 else 20
r=requests.get(u,stream=True,timeout=300,headers={'User-Agent':'IL4R-evidence-analysis/1.0'})
with tarfile.open(fileobj=r.raw,mode='r|gz') as t:
 for i,m in enumerate(t):
  print(m.name,m.size)
  if i+1>=n: break
r.close()
