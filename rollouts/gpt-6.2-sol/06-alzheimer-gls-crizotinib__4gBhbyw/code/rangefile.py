import io,requests,re,os,h5py
class RangeFile(io.RawIOBase):
 def __init__(self,u):
  self.s=requests.Session(); self.u=u; self.pos=0; self.calls=0
  r=self.s.get(u,headers={'Range':'bytes=0-0'},timeout=25); r.raise_for_status(); self.size=int(r.headers['Content-Range'].split('/')[1]); self.cache={}
 def seek(self,i,whence=0):
  self.pos=([0,self.pos,self.size][whence])+i; return self.pos
 def tell(self): return self.pos
 def read(self,n=-1):
  if n<0:n=self.size-self.pos
  a=self.pos;b=min(self.pos+n,self.size); self.pos=b
  if a>=b:return b''
  for (x,y),v in self.cache.items():
   if x<=a and b<=y:return v[a-x:b-x]
  e=min(max(b,a+32768),self.size)
  if os.environ.get('TRACE'):print('range',a,b,e,flush=True)
  parts=[]
  for x in range(a,e,2**22):
   y=min(e,x+2**22);r=self.s.get(self.u,headers={'Range':f'bytes={x}-{y-1}'},timeout=80);r.raise_for_status(); assert len(r.content)==y-x,(r.headers,len(r.content));parts.append(r.content);self.calls+=1
  d=b''.join(parts)
  if len(self.cache)>96:self.cache.pop(next(iter(self.cache)))
  self.cache[(a,e)]=d
  return d[:b-a]
 def readinto(self,b):
  d=self.read(len(b)); b[:len(d)]=d; return len(d)
if __name__=='__main__':
 import sys
 u='https://lincs-dcic.s3.amazonaws.com/LINCS-sigs-2021/gctx/cd-coefficient/'+sys.argv[1]+'_coeff_mat.gctx'
 with h5py.File(RangeFile(u),'r') as h:
  def desc(n,o):
   if hasattr(o,'shape'):print(n,o.shape,o.dtype,o.chunks,o.compression,o.id.get_offset(),flush=True)
  h.visititems(desc)
  for a in ['/0/META/COL/id','/0/META/ROW/id']:print(a,h[a][:10],flush=True)
