import sys,requests,re,time; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
for sid in ['GCST005068','GCST000759','GCST002222','GCST90081466','GCST90081494']:
 base='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'+sid[:4]+'001-'+sid[:4]+'000/'+sid if False else None
 try:
  d=requests.get('https://www.ebi.ac.uk/gwas/rest/api/v2/studies/'+sid,timeout=60).json(); base=d['full_summary_stats'].replace('http://','https://')
  r=requests.get(base,timeout=60); links=[x for x in re.findall(r'href="([^"]+)"',r.text) if x.endswith('.gz')]
  print('\n',sid,base,links)
  for x in links[:5]:
   if x.endswith('.tsv.gz'):
    h=requests.head(base+'/'+x,timeout=60); print(' ',x,h.headers.get('content-length'))
 except Exception as e: print(sid,type(e).__name__,e)
