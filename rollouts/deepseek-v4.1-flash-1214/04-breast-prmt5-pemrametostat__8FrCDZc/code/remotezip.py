import sys,os,io,zipfile
sys.path.insert(0,'/app/analysis');import netget,requests
class HTTPFile(io.RawIOBase):
 def __init__(self,url,block=2*1024*1024):
  self.url=url;self.block=block;self.pos=0;self.cache={}
  r=requests.get(url,headers={'Range':'bytes=0-0'},timeout=60);r.raise_for_status();self.size=int(r.headers['Content-Range'].split('/')[-1])
 def readable(self):return True
 def seekable(self):return True
 def tell(self):return self.pos
 def seek(self,off,whence=0):
  if whence==0:p=off
  elif whence==1:p=self.pos+off
  else:p=self.size+off
  if p<0:raise ValueError
  self.pos=min(p,self.size);return self.pos
 def read(self,n=-1):
  if n<0:n=self.size-self.pos
  n=min(n,self.size-self.pos)
  if n<=0:return b''
  out=bytearray();p=self.pos
  while n:
   b=p//self.block;off=p%self.block;end=min(self.size,(b+1)*self.block)-1
   if b not in self.cache:
    rr=requests.get(self.url,headers={'Range':f'bytes={b*self.block}-{end}'},timeout=180)
    rr.raise_for_status();self.cache[b]=rr.content
   take=min(n,len(self.cache[b])-off)
   if take<=0:raise IOError('range cache short')
   out.extend(self.cache[b][off:off+take]);p+=take;n-=take;self.pos+=take
  return bytes(out)
if __name__=='__main__':
 url=sys.argv[1]
 f=HTTPFile(url);z=zipfile.ZipFile(f)
 print('size',f.size,'entries',len(z.infolist()))
 for i in z.infolist():print(i.filename,i.file_size,i.compress_size,i.header_offset)
