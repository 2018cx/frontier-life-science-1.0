import sys,requests,time,os; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
files={
 'GCST90018961':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018961/harmonised/GCST90018961.h.tsv.gz.tbi','/app/data/raw/gwas/GCST90018961.h.tsv.gz.tbi'),
 'GCST90132315':('https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132315/harmonised/GCST90132315.h.tsv.gz.tbi','/app/data/raw/gwas/GCST90132315.h.tsv.gz.tbi')}
for k,(u,p) in files.items():
 if os.path.exists(p) and os.path.getsize(p)>10000: print('exists',k,os.path.getsize(p)); continue
 for i in range(10):
  try:
   r=requests.get(u,timeout=120); print(k,i,r.status_code,len(r.content));
   if r.status_code==200: open(p,'wb').write(r.content); break
  except Exception as e: print(k,i,type(e).__name__)
  time.sleep(2)
