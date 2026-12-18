import io,re,tarfile,requests,gzip,h5py
from pathlib import Path
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352490/suppl/GSE352490_RAW.tar'
out=Path('/app/data/raw/xenium');out.mkdir(exist_ok=True)
sizes={}
for l in Path('/app/analysis/raw/GSE352490_filelist.txt').read_text().splitlines():
 if l.startswith('File\t'):
  _,name,_,size,_=l.split('\t');sizes[name]=int(size)
pos=0
for i,(name,size) in enumerate(sizes.items()):
 if name.endswith(('cell_feature_matrix.h5','cell_metadata.csv.gz')):
  dest=out/name
  if not dest.exists():
   r=requests.get(base,headers={'Range':f'bytes={pos}-{pos+size+1023}'},timeout=120)
   if not r.ok:raise RuntimeError(r.status_code)
   stream=io.BytesIO(r.content) if pos%512==0 else io.BytesIO(r.content[512-pos%512:])
   with tarfile.open(fileobj=stream) as t:
    members=[x for x in t.getmembers() if x.isfile()]
    assert len(members)==1,(name,members)
    dest.write_bytes(t.extractfile(members[0]).read())
  print(i,name,pos,size,flush=True)
 pos+=512+((size+511)//512)*512
