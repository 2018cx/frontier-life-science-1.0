#!/usr/bin/env python3
import io,os,sys,requests
sys.path.insert(0,os.path.dirname(__file__));import dns_http
class HTTPRange(io.RawIOBase):
 def __init__(self,url,block=65536):
  self.url=url;self.block=block;self.pos=0;self.ua={'User-Agent':'Mozilla/5.0'};self.blocks={};self.s=requests.Session()
  r=self.s.head(url,timeout=30);r.raise_for_status();self.size=int(r.headers['content-length'])
 def seekable(self):return True
 def readable(self):return True
 def tell(self):return self.pos
 def seek(self,off,whence=0):
  self.pos={0:off,1:self.pos+off,2:self.size+off}[whence];return self.pos
 def _getblock(self,b):
  if b in self.blocks:return self.blocks[b]
  a=b*self.block;e=min(a+self.block-1,self.size-1)
  with self.s.get(self.url,headers={**self.ua,'Range':f'bytes={a}-{e}'},stream=True,timeout=(20,60)) as r:
   if r.status_code!=206:raise IOError(f'range failure {r.status_code}')
   data=r.content
  if len(data)!=e-a+1:raise IOError(f'range length {len(data)} != {e-a+1}')
  self.blocks[b]=data
  if len(self.blocks)>32:self.blocks.pop(next(iter(self.blocks)))
  return data
 def read(self,n=-1):
  if n<0:n=self.size-self.pos
  n=min(n,self.size-self.pos)
  if n<=0:return b''
  out=[]
  while n:
   b=self.pos//self.block;o=self.pos%self.block;c=self._getblock(b);take=min(n,len(c)-o)
   out.append(c[o:o+take]);self.pos+=take;n-=take
  return b''.join(out)
if __name__=='__main__':
 import zipfile
 u=sys.argv[1]
 with zipfile.ZipFile(HTTPRange(u)) as z:
  for i in z.infolist()[:100]:print(i.filename,i.file_size,i.compress_size)
