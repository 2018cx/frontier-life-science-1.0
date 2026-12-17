from pathlib import Path
import requests,gzip,concurrent.futures as cf,os
D=Path(__file__).resolve().parent/'data'
def get(i):
 gsm=f'GSM{5203391+i}';name=('oa'+str(i)) if i>=1 else ('normal'+str(i+3));prefix=f'{gsm}_{name}_filtered_';url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5203nnn/{gsm}/suppl/'
 for ext in ['features.tsv.gz','barcodes.tsv.gz','matrix.mtx.gz']:
  file=D/(prefix+ext);part=file.with_suffix('.part');u=url+file.name
  if file.exists():continue
  if ext!='matrix.mtx.gz':
   a=requests.get(u,timeout=50);a.raise_for_status();file.write_bytes(a.content);continue
  size=int(requests.head(u,timeout=30).headers['content-length']);start=max(0,part.stat().st_size-512) if part.exists() else 0
  def segment(pair):
   a,b=pair;res=requests.get(u,headers={'Range':f'bytes={a}-{b-1}'},timeout=120);assert res.status_code==206 and len(res.content)==b-a;print(name,a,b,flush=True);return res.content
  step=6*1024**2;chunks=[(a,min(size,a+step)) for a in range(start,size,step)]
  with cf.ThreadPoolExecutor(3) as pool:
   data=b''.join(pool.map(segment,chunks))
  if file.exists():continue
  if start>0:
   with open(part,'rb') as f:prev=f.read(start+512)
   assert prev[-512:]==data[:512];data=prev[:-512]+data
  dest=file.with_suffix('.partial');dest.write_bytes(data);assert len(data)==size
  with gzip.open(dest,'rb') as f:
   while f.read(2**20):pass
  dest.rename(file);print('verified',file,flush=True)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(3) as pool:list(pool.map(get,[-2,-1,0,1,2,3,4]))
