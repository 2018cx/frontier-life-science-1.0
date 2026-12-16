import sys,requests; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# OMIM search via Eutils for ACLY human phenotype, does not give answer conclusions beyond disorder record
r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',params={'db':'omim','term':'ACLY[all]','retmode':'json'},timeout=30); print(r.status_code,r.text[:500])
