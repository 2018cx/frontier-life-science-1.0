import sys,json,time
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
for spec in sys.argv[1:]:
 p,e=spec.split('/')
 for endpoint in [f'https://data.rcsb.org/rest/v1/core/polymer_entity/{p}/{e}',f'https://data.rcsb.org/rest/v1/core/polymer_entity_instance/{p}/{e}']:
  r=requests.get(endpoint,timeout=60); print(endpoint, r.status_code); print(r.text)
  time.sleep(.1)
