import sys,requests,time; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
u='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/Artery_Coronary.tsv.gz.tbi'
for i in range(10):
 try:
  r=requests.get(u,timeout=60); print(i,r.status_code,len(r.content)); 
  if r.status_code==200: open('/app/data/raw/gtex_artery_coronary.tbi','wb').write(r.content); break
 except Exception as e: print(i,type(e).__name__)
 time.sleep(1)
