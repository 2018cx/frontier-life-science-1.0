import sys,os,time
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
out='/app/data/raw/pdb';os.makedirs(out,exist_ok=True)
for acc in sys.argv[1:]:
 for ext in ['cif','pdb']:
  u=f'https://files.rcsb.org/download/{acc}.{ext}'
  for i in range(6):
   try:
    r=requests.get(u,timeout=120);print(acc,ext,r.status_code,len(r.content));
    if r.status_code==200:open(f'{out}/{acc}.{ext}','wb').write(r.content);break
   except Exception as e:print(e);time.sleep(2)
