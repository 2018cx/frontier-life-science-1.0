import sys,os,time
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
base='https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/596/S-EPMC11185596/'
out='/app/data/raw/tyk2_preprint';os.makedirs(out,exist_ok=True)
for p in ['Files/','S-EPMC11185596.tsv']:
 for attempt in range(5):
  try:
   r=requests.get(base+p,timeout=60);print(p,r.status_code,len(r.content));
   if r.status_code==200:
    open(os.path.join(out,p.replace('/','_')),'wb').write(r.content);break
  except Exception as e:print('retry',e);time.sleep(2)
