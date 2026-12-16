import io,gzip,struct,sys,re
from pathlib import Path
import requests
import concurrent.futures
D=Path('/app/data/raw'); T=Path('/app/analysis/tables')
# GRCh38 SLC5A2 ±500 kb; TTN ±50 kb as a positive-control locus.
regions=[('16',30983002,31990860),('2',178475000,178818000)]
paths={'GCST90668010':'GCST90668001-GCST90669000','GCST90668011':'GCST90668001-GCST90669000','GCST90654628':'GCST90654001-GCST90655000','GCST90477960':'GCST90477001-GCST90478000','GCST90475983':'GCST90475001-GCST90476000','GCST90477961':'GCST90477001-GCST90478000'}
def extract(study):
 u=f'http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/{paths[study]}/{study}/harmonised/{study}.h.tsv.gz'
 def get(url,off=None):
  for k in range(3):
   try:
    h={} if off is None else {'Range':f'bytes={off[0]}-{off[1]}','Accept-Encoding':'identity'}
    with requests.get(url,headers=h,timeout=(10,25),stream=True) as r:
     if off is not None and (r.status_code!=206 or not r.headers.get('Content-Range','').startswith(f'bytes {off[0]}-')):raise RuntimeError((r.status_code,r.headers.get('Content-Range')))
     r.raise_for_status();return r.content
   except Exception as e: print(study,url[-35:],off,str(e),flush=True)
  raise RuntimeError(url)
 b=io.BytesIO(gzip.decompress(get(u+'.tbi'))); assert b.read(4)==b'TBI\x01'; n,*_,namesize=struct.unpack('<8i',b.read(32)); names=b.read(namesize).decode().strip('\0').split('\0'); t={}
 for name in names:
  vals={}
  for _ in range(struct.unpack('<i',b.read(4))[0]):
   binno,nc=struct.unpack('<Ii',b.read(8)); vals[binno]=[struct.unpack('<QQ',b.read(16)) for _ in range(nc)]
  ni=struct.unpack('<i',b.read(4))[0]; lin=list(struct.unpack(f'<{ni}Q',b.read(ni*8)));t[name]=(vals,lin)
 def blocks(raw):
  off=0
  while off+18<=len(raw):
   assert raw[off:off+4]==b'\x1f\x8b\x08\x04'
   size=struct.unpack_from('<H',raw,off+16)[0]+1
   if off+size>len(raw):break
   yield gzip.decompress(raw[off:off+size]);off+=size
 hd=next(blocks(get(u,(0,65535)))).decode().splitlines()[0]
 print(study,'header',hd,flush=True)
 for chrom,a,b in regions:
  vals,lin=t[chrom if chrom in t else 'chr'+chrom]; s=a-1;e=b-1; bins=[0]+[i for shift,start in [(26,1),(23,9),(20,73),(17,585),(14,4681)] for i in range(start+(s>>shift),start+(e>>shift)+1)]
  floor=lin[s>>14]; chunks=[(max(x,floor),y) for bin in bins for x,y in vals.get(bin,[]) if y>floor]; off=min(x>>16 for x,y in chunks); end=max(y>>16 for x,y in chunks)+65535
  part=b''.join(blocks(get(u,(off,end))))
  lines=[]; col=hd.lstrip('#').split('\t'); ic=col.index('chromosome'); ip=col.index('base_pair_location')
  for l in part.decode().splitlines()[1:-1]:
   f=l.split('\t');
   if len(f)>ip and f[ic].removeprefix('chr')==chrom and f[ip].isdigit() and a<=int(f[ip])<=b:lines.append(l)
  (T/f'{study}_chr{chrom}_region.tsv').write_text(hd+'\n'+'\n'.join(lines)+'\n');print(study,chrom,a,b,off,end,'rows',len(lines),flush=True)
with concurrent.futures.ThreadPoolExecutor(4) as ex:
 jobs={ex.submit(extract,s):s for s in (sys.argv[1:] or paths)}
 for job in concurrent.futures.as_completed(jobs):
  try:job.result()
  except Exception as e:print(jobs[job],repr(e),flush=True)
