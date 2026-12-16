import gzip,struct,requests,concurrent.futures as cf,os
from moreurls import d
def offsets(k):
 x=gzip.open(k+'.tbi','rb');h=struct.unpack('<4s8i',x.read(36));names=x.read(h[-1]).decode().split('\0');
 for n in names:
  for _ in range(int.from_bytes(x.read(4),'little')):
   b,c=struct.unpack('<Ii',x.read(8));x.read(c*16)
  m=int.from_bytes(x.read(4),'little');v=struct.unpack('<%dQ'%m,x.read(8*m))
  if n=='19':return v[9900000>>14]>>16,(v[10800000>>14]>>16)+65536
def one(k):
 try:
  if not os.path.exists(k+'.tbi'):open(k+'.tbi','wb').write(requests.get(d[k]+'.tbi').content)
  s,e=offsets(k);print(k,s,e,flush=True);r=requests.get(d[k],headers={'Range':f'bytes={s}-{e}'},stream=True);print(k,r.status_code,r.headers.get('Content-Range'),flush=True)
  if r.status_code==206:open(k+'.part','wb').write(r.content)
 except Exception as ex:print(ex)
with cf.ThreadPoolExecutor(8) as pool:list(pool.map(one,[k for k in d if 'sexes' in k or k in ['vcf','fg']]))
