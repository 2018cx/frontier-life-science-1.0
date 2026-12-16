import sys
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil, requests
acc=sys.argv[1]
url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=full'
r=requests.get(url,timeout=120); r.raise_for_status()
open(f'/app/analysis/data/{acc}_family.soft','wb').write(r.content)
print(acc,len(r.content))
