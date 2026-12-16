import sys,json,urllib.request
sys.path.insert(0,'/app/analysis')
import netfetch
url=sys.argv[1]; infile=sys.argv[2]; out=sys.argv[3]
data=open(infile,'rb').read()
req=urllib.request.Request(url,data=data,headers={'Content-Type':'application/json','User-Agent':'evidence-rebuild/1.0'})
with urllib.request.urlopen(req,timeout=60) as r: b=r.read()
open(out,'wb').write(b); print(len(b),out)
