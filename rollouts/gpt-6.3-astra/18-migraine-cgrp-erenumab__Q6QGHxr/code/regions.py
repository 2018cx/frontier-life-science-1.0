import gzip,struct,requests,io,concurrent.futures as cf,os
from Bio import bgzf
u='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_G6_MIGRAINE.gz'
def indices(path):
 f=gzip.open(path);assert f.read(4)==b'TBI\1'
 def number():return struct.unpack('<i',f.read(4))[0]
 n=number();f.read(24);names=f.read(number()).decode().strip('\0').split('\0');idx={}
 for name in names:
  for _ in range(number()):f.read(4);f.read(number()*16)
  m=number();idx[name]=struct.unpack('<%dQ'%m,f.read(m*8))
 return idx
idx=indices('finnindex');print(list(idx))
genes={}
for l in gzip.open('genes2.gz','rt'):
 a=l.split();g=a[12];c=a[2][3:];s=int(a[4])+1;e=int(a[5]);
 if c in idx:
  x,y=genes.get((g,c),(s,e));genes[g,c]=min(s,x),max(e,y)
def fetch(k):
 g,c=k;s,e=genes[k];print(g,c,s,e,flush=True);start=s-500000;end=e+500000;off=idx[c][(start-1)//16384];lo=off>>16;hi=(idx[c][end//16384+2]>>16)+65536
 r=requests.get(u,headers={'Range':f'bytes={lo}-{hi}'},timeout=30);assert r.status_code==206
 f=bgzf.BgzfReader(fileobj=io.BytesIO(r.content),mode='rb');f.seek(off%65536)
 with open(g+'.tsv','wb') as out:
  out.write(gzip.open('finn.gz').readline())
  while True:
   l=f.readline();a=l.split();p=int(a[1]);
   if p>end:break
   if p>=start:out.write(l)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(6) as ex:list(ex.map(fetch,[k for k in genes if k[0] in ['CALCA','CALCRL','RAMP1','CALCR','TRPM8','PHACTR1']]))
