import sys,json,urllib.parse
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
q=sys.argv[1]; out=sys.argv[2]
params={'q':q,'num':10000,'start':0,'attrs':'pvalue,gene(*),SNP(*),zscore,FDR,nr_samples,nr_cohorts,assessed_allele,other_allele'}
r=requests.get('https://eqtlgen.molgeniscloud.org/api/v2/eqtlgen_v2_cis_eqtl',params=params,timeout=300)
print(r.status_code,len(r.content),r.url)
open(out,'wb').write(r.content)
