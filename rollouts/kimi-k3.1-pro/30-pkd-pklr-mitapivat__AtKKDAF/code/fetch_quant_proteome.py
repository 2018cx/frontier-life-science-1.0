from pathlib import Path
import requests,zipfile,hashlib,time
root=Path('/app/data/raw/pride');root.mkdir(exist_ok=True,parents=True)
files=['txt_MaxQuant_Hb-depletion_triplicate.zip','PXD002339_community_annotated.sdrf.tsv','PXD000434_community_annotated.sdrf.tsv','RawFileCatalogue.txt']
for name in files:
 acc='PXD000434' if name.startswith('PXD000434') else 'PXD002339'
 date='2014/02' if acc=='PXD000434' else '2018/10'
 url=f'https://ftp.pride.ebi.ac.uk/pride/data/archive/{date}/{acc}/{name}'
 r=requests.get(url,timeout=180)
 print(name,r.status_code,len(r.content),flush=True)
 if r.status_code==200:
  p=root/name;p.write_bytes(r.content);print('sha',hashlib.sha256(r.content).hexdigest())
  if name.endswith('.zip'):
   z=zipfile.ZipFile(p);print(z.namelist())
   for n in z.namelist():
    if n.endswith('/') or n.startswith('__MACOSX'):continue
    data=z.read(n);(root/Path(n).name).write_bytes(data)
