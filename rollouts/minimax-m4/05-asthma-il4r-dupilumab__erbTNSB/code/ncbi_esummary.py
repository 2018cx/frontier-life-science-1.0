import sys,json
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
ids=','.join(sys.argv[2:]);out=sys.argv[1]
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':ids,'retmode':'json'},timeout=120)
print(r.status_code,len(r.content));open(out,'wb').write(r.content)
