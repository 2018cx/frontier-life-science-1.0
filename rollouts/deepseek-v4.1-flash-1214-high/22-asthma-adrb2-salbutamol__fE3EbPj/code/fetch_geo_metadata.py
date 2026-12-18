import requests, gzip, os
# Save raw GEO series metadata for GSE94335 missing matrix and auxiliary datasets used for meta-analysis.
for gse in ['GSE94335','GSE4499','GSE13168']:
 p=f'/app/analysis/data/{gse}.txt'
 if not os.path.exists(p):
  r=requests.get(f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=brief',timeout=60)
  print(gse,r.status_code,len(r.text)); open(p,'w').write(r.text)
