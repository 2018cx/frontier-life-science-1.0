import os,io,requests,time
class HTTPRange(io.RawIOBase):
 def __init__(self,url):
  self.url=url;self.pos=0;self.cache={};self.log=[];self.nreq=0;self.bytes=0
  self.size=int(requests.head(url,timeout=120).headers['content-length'])
 def seekable(self):return True
 def readable(self):return True
 def tell(self):return self.pos
 def seek(self,offset,whence=0):
  self.pos=offset if whence==0 else self.pos+offset if whence==1 else self.size+offset;return self.pos
 def read(self,n=-1):
  if self.pos>=self.size:return b''
  if n<0:n=min(self.size-self.pos,16_777_216)
  out=[];todo=n
  while todo:
   block=self.pos//1048576;off=self.pos%1048576;take=min(todo,1048576-off)
   if block not in self.cache:
    start=block*1048576;end=min(start+1048575,self.size-1)
    for trial in range(5):
     try:
      r=requests.get(self.url,headers={'Range':f'bytes={start}-{end}'},timeout=180)
      if r.status_code==206:break
     except Exception:
      if trial==4:raise
      time.sleep(2**trial)
    self.cache[block]=r.content;self.nreq+=1;self.bytes+=len(r.content)
   out.append(self.cache[block][off:off+take]);self.pos+=take;todo-=take
  z=b''.join(out);self.log.append((n,len(z)));return z
 def readinto(self,b):
  z=self.read(len(b));b[:len(z)]=z;return len(z)
if __name__=='__main__':
 import h5py
 f=HTTPRange('https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/level4/level4_beta_trt_cp_n1805898x12328.gctx')
 f=io.BufferedReader(f,buffer_size=1048576)
 with h5py.File(f,'r') as h:
  print(list(h['/'].keys()));print(h.visititems(lambda n,o:print(n,type(o).__name__,getattr(o,'shape',''))))
 print('requests',f.nreq,'MB',f.bytes/1e6,'cacheblocks',list(f.cache),'sizes',f.log[:50])
