import sys,urllib.parse
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
term=sys.argv[1]; out=sys.argv[2]
params={'db':'gds','term':term,'retmode':'json','retmax':500}
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params=params,timeout=120)
print(r.status_code,len(r.content),r.url);open(out,'wb').write(r.content)
