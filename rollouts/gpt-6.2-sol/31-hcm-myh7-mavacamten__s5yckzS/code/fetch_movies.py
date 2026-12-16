from remotezip import RemoteZip
import requests, struct, zlib, concurrent.futures,sys,re
from zip_listing import URL,D
from collections import Counter
MOV=D/'movies';MOV.mkdir(exist_ok=True)
def pick(files,n_per_group):
 # Match acquisition date and differentiation across conditions; use deterministic filename order.
 out=[]
 for date in (sys.argv[3:] or ['2022_10_13','2022_10_22']):
  for condition in ('control','mavacamten_0p1uM','isoprenaline_10uM'):
   group=sorted((x for x in files if x.filename.endswith('.tif') and f'/{condition}/{date}' in x.filename),key=lambda x:x.filename)
   out.extend(group[:n_per_group]);print(date,condition,len(group),len(group[:n_per_group]),flush=True)
 return out
def unpack(x,max_comp):
 f=MOV/(x.filename.rsplit('/',1)[1]+f'.{max_comp}.tif')
 if f.exists():return f
 sz=min(x.compress_size+8192,max_comp); lo=x.header_offset;hi=lo+sz-1
 r=requests.get(URL+f'&range_key={lo}-{hi}',headers={'Range':f'bytes={lo}-{hi}'},timeout=(20,75),stream=True)
 assert r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {lo}-{hi}/'),(r.status_code,r.headers)
 it=r.iter_content(2**18); chunk=next(it);assert chunk[:4]==b'PK\x03\x04'; a,b=struct.unpack_from('<HH',chunk,26); start=30+a+b; assert x.compress_type==8
 d=zlib.decompressobj(-15); t=f.with_suffix('.part')
 with t.open('wb') as h:
  h.write(d.decompress(chunk[start:]))
  for chunk in it:
   h.write(d.decompress(chunk))
   if d.eof:break
 t.rename(f); print(f.name,x.compress_size,f.stat().st_size,flush=True);return f
if __name__=='__main__':
 n=int(sys.argv[1]);max_comp=int(sys.argv[2]);
 with RemoteZip(URL,timeout=30,initial_buffer_size=256*1024) as z: movies=pick(z.infolist(),n)
 with concurrent.futures.ThreadPoolExecutor(max_workers=8) as e: list(e.map(lambda x:unpack(x,max_comp),movies))
