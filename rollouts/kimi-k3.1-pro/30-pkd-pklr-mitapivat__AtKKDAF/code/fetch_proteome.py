from pathlib import Path
import requests,json,re,time
ROOT=Path('/app/data/raw');dest=ROOT/'pride';dest.mkdir(exist_ok=True,parents=True)
for acc in ['PXD000434','PXD002339','PXD017276']:
 r=requests.get(f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}',timeout=90);(dest/f'{acc}_metadata.json').write_bytes(r.content)
 print(acc,r.status_code,len(r.content),r.text[:1600])
 r=requests.get(f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}/files/all',timeout=120)
 (dest/f'{acc}_files.json').write_bytes(r.content)
 print('files',r.status_code,len(r.content))
 if r.status_code==200:
  for f in r.json():
   print('FILE',acc,f.get('fileCategory'),f.get('fileName'),f.get('fileSizeBytes'),f.get('publicFileLocations'))
