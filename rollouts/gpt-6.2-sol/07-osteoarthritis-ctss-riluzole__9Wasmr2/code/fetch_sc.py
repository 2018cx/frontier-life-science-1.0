import concurrent.futures as ex, pathlib, subprocess as sp, re, os, shutil
base='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255460/suppl/GSE255460_sc_counts.txt.tar.gz'; dst=pathlib.Path('/app/data/raw'); n=279220703; size=5_000_000
folder=dst/'range_sc';folder.mkdir(exist_ok=True)
def get(start):
 end=min(start+size,n)-1; p=folder/str(start); h=p.with_suffix('.hdr')
 if p.exists() and p.stat().st_size==end-start+1 and h.exists() and f'bytes {start}-{end}/{n}' in h.read_text():return p
 for k in range(4):
  c=sp.run(['curl','-fsSL','--max-time','110','-r',f'{start}-{end}','-D',str(h),'-o',str(p),base+f'?block={start}&try={k}'],capture_output=True)
  if not c.returncode and p.stat().st_size==end-start+1 and f'bytes {start}-{end}/{n}' in h.read_text():
   print('chunk',start,flush=True);return p
 raise RuntimeError((start,c.stderr))
with ex.ThreadPoolExecutor(32) as e:
 parts=list(e.map(get,range(0,n,size)))
f=dst/'GSE255460_complete.tar.gz';
with open(f,'wb') as o:
 for p in parts:
  with open(p,'rb') as r:shutil.copyfileobj(r,o)
sp.run(['gzip','-t',str(f)],check=True);print('complete',f.stat().st_size)
