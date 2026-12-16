import sys,requests
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
urls=[
'https://api.ncbi.nlm.nih.gov/variation/v0/beta/gene/TTR',
'https://api.ncbi.nlm.nih.gov/variation/v0/beta/gene/7276',
'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=TTR%5Bgene%5D&retmax=10&retmode=json',
'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id=12582&retmode=json',
'https://www.ncbi.nlm.nih.gov/clinvar/?term=TTR%5Bgene%5D&report=xml'
]
for u in urls:
 try:
  r=requests.get(u,timeout=60); print('\n',u,r.status_code,len(r.content),r.headers.get('content-type')); print(r.text[:1500])
 except Exception as e: print(u,e)
