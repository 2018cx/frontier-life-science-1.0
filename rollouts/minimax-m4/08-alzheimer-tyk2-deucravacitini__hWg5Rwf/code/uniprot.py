import sys,os,time
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
for acc in sys.argv[1:]:
 u=f'https://rest.uniprot.org/uniprotkb/{acc}.fasta'
 for i in range(6):
  try:
   r=requests.get(u,timeout=60);print(acc,r.status_code,len(r.content));
   if r.status_code==200:open(f'/app/data/raw/{acc}.fasta','wb').write(r.content);break
  except Exception as e:print(e);time.sleep(2)
