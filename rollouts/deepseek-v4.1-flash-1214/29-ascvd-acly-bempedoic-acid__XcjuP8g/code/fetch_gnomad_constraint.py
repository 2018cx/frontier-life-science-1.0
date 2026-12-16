import sys,requests,time,os; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
urls=['https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/constraint/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz',
'https://storage.googleapis.com/gcp-public-data--gnomad/release/v4.1/constraint/gnomad.v4.1.constraint_metrics.tsv']
for u in urls:
 try:
  h=requests.head(u,timeout=30); print(u,h.status_code,h.headers.get('content-length'))
 except Exception as e: print(type(e).__name__,e)
