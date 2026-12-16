import sys,struct,zlib
sys.path.insert(0,'/app/analysis/scripts');import net,requests
class RemoteZip:
 def __init__(self,url):
  self.url=url; self.s=requests.Session(); h=self.s.head(url,timeout=30); self.size=int(h.headers['content-length']); self.entries=self._central()
  self.by_name={e['name']:e for e in self.entries}
 def get(self,start,end):
  for attempt in range(5):
   try:
    r=self.s.get(self.url,headers={'Range':f'bytes={start}-{end}'},timeout=120);r.raise_for_status();break
   except requests.RequestException:
    if attempt==4: raise
  if len(r.content)!=end-start+1: raise IOError((len(r.content),start,end))
  return r.content
 def _central(self):
  n=min(self.size,65557); tail=self.get(self.size-n,self.size-1); i=tail.rfind(b'PK\x05\x06')
  if i<0: raise ValueError('EOCD not found')
  sig,disk,cdisk,n_disk,n_total,cdsize,cdoff,clen=struct.unpack('<IHHHHIIH',tail[i:i+22]);
  cd=self.get(cdoff,cdoff+cdsize-1); out=[];p=0
  for _ in range(n_total):
   if cd[p:p+4]!=b'PK\x01\x02': raise ValueError(('bad central',p,cd[p:p+4]))
   (sig,vmade,vneed,flag,comp,mt,md,crc,cs,us,nl,el,cl,ds,ia,ea,off)=struct.unpack('<IHHHHHHIIIHHHHHII',cd[p:p+46]);p+=46
   fn=cd[p:p+nl].decode('utf-8','replace');p+=nl+el+cl
   out.append({'name':fn,'comp':comp,'csize':cs,'usize':us,'offset':off,'crc':crc})
  return out
 def read(self,e):
  h=self.get(e['offset'],e['offset']+29); sig,ver,flag,comp,mt,md,crc,cs,us,nl,el=struct.unpack('<IHHHHHIIIHH',h[:30])
  raw=self.get(e['offset']+30+nl+el,e['offset']+30+nl+el+e['csize']-1)
  if e['comp']==0:return raw
  if e['comp']==8:return zlib.decompress(raw,-15)
  raise ValueError(e['comp'])
if __name__=='__main__':
 z=RemoteZip(sys.argv[1]);
 for e in z.entries:print(e['usize'],e['csize'],e['name'])
