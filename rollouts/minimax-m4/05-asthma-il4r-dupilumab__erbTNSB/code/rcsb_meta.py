import sys,json,time
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
for p in sys.argv[1:]:
 u='https://data.rcsb.org/rest/v1/core/entry/'+p
 r=requests.get(u,timeout=60); print(r.status_code); print(r.text)
 time.sleep(.2)
