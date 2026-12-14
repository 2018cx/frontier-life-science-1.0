import requests,pathlib,time
base='https://ftp.ebi.ac.uk/pub/databases/microarray/data/experiment/GEOD'
for acc in ['E-GEOD-29652','E-GEOD-13214','E-GEOD-77320','E-GEOD-62663','E-GEOD-29378']:
 dest=pathlib.Path('data')/acc.replace('E-GEOD-','GSE')/f'{acc}.sdrf.txt'
 if dest.exists():continue
 for i in range(8):
  try:
   r=requests.get(f'{base}/{acc}/{acc}.sdrf.txt',timeout=120);r.raise_for_status();dest.write_bytes(r.content);print(dest,len(r.content));break
  except Exception as e:print('retry',i,e);time.sleep(1+i)
