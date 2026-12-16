import sys,requests,zlib,struct,time; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
class BGZF:
 def __init__(self,u): self.u=u; self.s=requests.Session()
 def get(self,a,b):
  for i in range(8):
   try:
    r=self.s.get(self.u,headers={'Range':f'bytes={a}-{b}'},timeout=120)
    if r.status_code not in (200,206): raise RuntimeError(r.status_code)
    return r.content
   except Exception:
    if i==7:raise
    time.sleep(2)
 def block(self,off):
  d=self.get(off,off+131071)
  if d[:2]!=b'\x1f\x8b': raise RuntimeError('bad gzip at '+str(off))
  xlen=struct.unpack_from('<H',d,10)[0]; p=12; bs=None
  while p+4<=12+xlen:
   a,b,l=struct.unpack_from('<BBH',d,p)
   if (a,b)==(66,67) and l==2: bs=struct.unpack_from('<H',d,p+4)[0]+1;break
   p+=4+l
  if not bs or len(d)<bs: raise RuntimeError('bad block')
  return bs,zlib.decompress(d[:bs],16+zlib.MAX_WBITS)
 # Locate first BGZF block with a record chromosome target using binary search? Because offsets don't align, find any BGZF candidate around estimate by scanning local windows.
 def scan_near(self,est,window=400000):
  a=max(0,est-window); d=self.get(a,est+window)
  pos=[]; i=1
  while True:
   j=d.find(b'\x1f\x8b\x08\x04',i)
   if j<0:break
   # verify BC extra and BSIZE sane
   st=a+j; xlen=struct.unpack_from('<H',d,j+10)[0]; p=j+12; bs=None
   while p+4<=j+12+xlen:
    aa,bb,ll=struct.unpack_from('<BBH',d,p)
    if (aa,bb)==(66,67) and ll==2: bs=struct.unpack_from('<H',d,p+4)[0]+1;break
    p+=4+ll
   if bs and 28<=bs<=65536: pos.append(st)
   i=j+1
  return pos
