from net import requests
import struct,sys,zlib
class RemoteZip:
 def __init__(self,url):
  self.url=url; r=requests.head(url,timeout=60); self.n=int(r.headers['content-length'])
  tail=self.get(self.n-65557,self.n-1); i=tail.rfind(b'PK\x05\x06'); assert i>=0
  end=self.n-65557+i; vals=struct.unpack_from('<4s4H2IH',tail,i); self.count=vals[4]; self.cdsize=vals[5]; self.cdoff=vals[6]
  cd=self.get(self.cdoff,self.cdoff+self.cdsize-1); self.entries={}; p=0
  while p<len(cd):
   if cd[p:p+4]!=b'PK\x01\x02':break
   method=struct.unpack_from('<H',cd,p+10)[0]; csize,usize=struct.unpack_from('<II',cd,p+20); nl,xl,cl=struct.unpack_from('<HHH',cd,p+28); off=struct.unpack_from('<I',cd,p+42)[0]; name=cd[p+46:p+46+nl].decode()
   self.entries[name]=(method,csize,usize,off); p+=46+nl+xl+cl
 def get(self,a,b):
  for k in range(10):
   try:
    r=requests.get(self.url,headers={'Range':f'bytes={a}-{b}'},timeout=120)
    if r.status_code==206 and len(r.content)==b-a+1:return r.content
   except Exception:pass
  raise RuntimeError((a,b))
 def read(self,name):
  method,csize,usize,off=self.entries[name]; h=self.get(off,off+29); nl,xl=struct.unpack_from('<HH',h,26); data=self.get(off+30+nl+xl,off+30+nl+xl+csize-1)
  if method==0:return data
  if method==8:return zlib.decompress(data,-15)
  raise RuntimeError(method)
if __name__=='__main__':
 z=RemoteZip(sys.argv[1]); print(z.count,len(z.entries),z.cdsize)
 for k,v in z.entries.items():print(v[2],v[1],k)
