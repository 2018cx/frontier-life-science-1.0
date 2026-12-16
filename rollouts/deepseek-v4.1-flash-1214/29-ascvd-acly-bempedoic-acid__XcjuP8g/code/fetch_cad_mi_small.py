import sys,requests,os,time,re; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
files={'GCST90081466':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90081001-GCST90082000/GCST90081466/GCST90081466_buildGRCh38.tsv.gz',
       'GCST90081494':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90081001-GCST90082000/GCST90081494/GCST90081494_buildGRCh38.tsv.gz'}
for sid,u in files.items():
 p=f'/app/data/raw/gwas/{sid}.tsv.gz'
 for i in range(8):
  try:
   r=requests.get(u,timeout=120); print(sid,r.status_code,len(r.content));
   if r.status_code==200: open(p,'wb').write(r.content); break
  except Exception as e: print('retry',i,type(e).__name__);time.sleep(2)
