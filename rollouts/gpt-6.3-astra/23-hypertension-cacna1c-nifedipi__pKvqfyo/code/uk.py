import gzip,struct,requests,concurrent.futures as cf,zlib
def read(b):
 s=b''
 while b:
  obj=zlib.decompressobj(31);s+=obj.decompress(b);b=obj.unused_data
 return s
def extract(item):
 trait,code=item;url=f'https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/continuous-{code}-both_sexes-irnt.tsv.bgz';f=gzip.open(trait+'.idx');print(f.read(4));i=lambda:struct.unpack('<i',f.read(4))[0];n=i();f.read(24);names=f.read(i()).split(b'\0');print(names[:13]);
 def chunk(a,b):
  r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},stream=True,timeout=60);print(trait,r.status_code,r.headers.get('Content-Range'),flush=True);assert r.status_code==206;return read(r.content)
 h=chunk(0,65535).splitlines()[0];print(h[:700]);
 for k in range(n):
  for j in range(i()):
   binid=i();f.read(i()*16)
  l=[struct.unpack('<Q',f.read(8))[0]>>16 for j in range(i())]
  if names[k] in [b'12',b'chr12']:
   s=chunk(l[100],l[200]+65536);open(trait+'.tsv','wb').write(b'\n'.join([h]+s.splitlines()[1:-1]));break
with cf.ThreadPoolExecutor(2) as pool:list(pool.map(extract,[('sbp',4080),('dbp',4079)]))
