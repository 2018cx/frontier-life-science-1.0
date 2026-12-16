import sys,requests,zlib,concurrent.futures,time,struct,os
sys.path.insert(0,'/app/analysis/scripts');from remote_zip import RemoteZip
url=sys.argv[1];want=sys.argv[2];out=sys.argv[3];z=RemoteZip(url);e=z.by_name[want];print('entry',e,flush=True)
h=z.get(e['offset'],e['offset']+29);sig,ver,flag,comp,mt,md,crc,cs,us,nl,el=struct.unpack('<IHHHHHIIIHH',h);off=e['offset']+30+nl+el;chunk=1024*1024
ranges=[(a,min(a+chunk-1,cs-1)) for a in range(0,cs,chunk)]
def get(rg):
 a,b=rg
 for i in range(8):
  try:
   x=requests.get(url,headers={'Range':f'bytes={off+a}-{off+b}'},timeout=180);x.raise_for_status()
   if len(x.content)!=b-a+1:raise IOError((len(x.content),a,b))
   return a,x.content
  except Exception:
   if i==7:raise
   time.sleep(2*(i+1))
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
 parts=[]
 for i,p in enumerate(ex.map(get,ranges),1):
  parts.append(p)
  if i%10==0 or i==len(ranges):print(i,'/',len(ranges),flush=True)
parts.sort(); compd=b''.join(p for a,p in parts);del parts
raw=zlib.decompress(compd,-15);del compd;open(out,'wb').write(raw);print('done',len(raw),flush=True)
