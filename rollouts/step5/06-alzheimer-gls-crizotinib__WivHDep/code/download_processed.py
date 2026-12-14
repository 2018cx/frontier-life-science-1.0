import requests, pathlib, zipfile, time, json
BASE='https://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/GEOD'
out=pathlib.Path('data'); out.mkdir(exist_ok=True)
def get(url,dest,timeout=180):
 dest=pathlib.Path(dest);dest.parent.mkdir(parents=True,exist_ok=True)
 if dest.exists() and dest.stat().st_size>0:print('exists',dest);return
 for i in range(8):
  try:
   r=requests.get(url,timeout=timeout);r.raise_for_status();dest.write_bytes(r.content);print('downloaded',dest,len(r.content));return
  except Exception as e:print('retry',i,url,repr(e));time.sleep(1+i)
 raise RuntimeError(url)
for acc in ['E-GEOD-29652','E-GEOD-13214','E-GEOD-77320','E-GEOD-62663','E-GEOD-29378']:
 z=out/f'{acc}.processed.1.zip'
 get(f'{BASE}/{acc}/{acc}.processed.1.zip',z)
 folder=out/acc.replace('E-GEOD-','GSE');folder.mkdir(exist_ok=True)
 try:
  with zipfile.ZipFile(z) as zz:
   zz.extractall(folder)
  print('extracted',acc)
 except Exception as e: print('BAD ZIP',acc,e)
