import io,re,zipfile,requests,sys,time
from pathlib import Path
class ZipRemote(io.RawIOBase):
 def __init__(self,url,size):self.url=url;self.size=size;self.pos=0;self.s=requests.Session()
 def tell(self):return self.pos
 def seekable(self):return True
 def readable(self):return True
 def seek(self,off,whence=0):
  self.pos={0:0,1:self.pos,2:self.size}[whence]+off;return self.pos
 def read(self,n=-1):
  if n<0:n=self.size-self.pos
  n=min(n,self.size-self.pos)
  if n<=0:return b''
  chunks=[]
  while n:
   start=self.pos;t=min(n,4*1024*1024);end=start+t-1
   for i in range(4):
    try:
     r=self.s.get(self.url,headers={'Range':f'bytes={start}-{end}'},timeout=18,stream=True)
     if r.status_code!=206 or not r.headers.get('Content-Range','').startswith(f'bytes {start}-{end}/'): raise ValueError((r.status_code,r.headers))
     b=r.content
     assert len(b)==t
     break
    except Exception as e:
     if i==3:raise
   self.pos+=t;n-=t;chunks.append(b)
  return b''.join(chunks)
if __name__=='__main__':
 url='https://ftp.pride.ebi.ac.uk/pride/data/archive/2020/03/PXD018117/20200318-qx-final.zip'
 with zipfile.ZipFile(ZipRemote(url,1354568650)) as z:
  for i in z.infolist():
   if i.compress_size<25000000 or 'proteinGroups' in i.filename:
    print(i.filename,i.file_size,i.compress_size,flush=True)
    if 'proteinGroups.txt' in i.filename:
     Path('data/raw/PXD018117_proteinGroups.txt').write_bytes(z.read(i)); print('extracted',i.filename,flush=True)
