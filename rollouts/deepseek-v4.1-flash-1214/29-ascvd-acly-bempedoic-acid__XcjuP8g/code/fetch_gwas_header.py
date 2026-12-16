import sys,requests,zlib,time,struct; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
urls={
'GCST90018961':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018961/harmonised/GCST90018961.h.tsv.gz',
'GCST90132315':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132315/harmonised/GCST90132315.h.tsv.gz',
'GCST005195':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005195/harmonised/29212778-GCST005195-EFO_0000378.h.tsv.gz',
'GCST006307':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006307/harmonised/29404214-GCST006307-EFO_0004611.h.tsv.gz'}
for name,u in urls.items():
 for i in range(8):
  try:
   r=requests.get(u,headers={'Range':'bytes=0-65535'},timeout=60); break
  except Exception: time.sleep(2)
 d=zlib.decompressobj(16+zlib.MAX_WBITS); t=d.decompress(r.content).decode(errors='replace')
 print('\n',name,r.status_code,len(r.content)); print('\n'.join(t.splitlines()[:8]))
