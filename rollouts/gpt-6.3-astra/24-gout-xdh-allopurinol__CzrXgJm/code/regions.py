import gzip,struct,requests,concurrent.futures as ft,os
from pyliftover import LiftOver
lo=LiftOver('chain.gz')
regions=[(2,31557187,31637581),(4,9900000,10100000),(4,89000000,89200000),(11,64300000,64500000),(6,25700000,25900000),(1,145400000,145700000),(12,111800000,112000000),(2,27600000,27800000)]
def index(n):
 f=gzip.open(n+'.gz.tbi');read=lambda:struct.unpack('<i',f.read(4))[0];f.read(32);names=f.read(read()).strip(b'\0').split(b'\0');ix={}
 for i in range(len(names)):
  for _ in range(read()):f.read(4);f.read(16*read())
  k=read();ix[i+1]=[x>>16 for x in struct.unpack('<%dQ'%k,f.read(8*k))]
 return ix
indexes={n:index(n) for n in ['pan','fin']};urls=dict(x.strip().split(' ',1) for x in open('sources'))
def run(t):
 n,(c,a,b)=t;fn=n+str(a)+'.tsv';ix=indexes[n][c]
 if os.path.exists(fn):return
 if n=='fin':
  a,b=[lo.convert_coordinate('chr'+str(c),x)[0][1] for x in (a,b)]
 s,e=ix[(a>>14)-1],ix[(b>>14)+3];assert 0<e-s<5000000,(s,e)
 r=requests.get(urls[n+'.gz'],headers={'Range':f'bytes={s}-{e-1}'},timeout=40);assert r.status_code==206
 lines=gzip.decompress(r.content).splitlines()[1:-1];print(fn,a,b,len(lines),lines[0][:26],lines[-1][:26],flush=True);open(fn,'wb').write(b'\n'.join(lines)+b'\n')
if __name__=='__main__':
 with ft.ThreadPoolExecutor(12) as p:
  for x in ft.as_completed([p.submit(run,(n,r)) for n in indexes for r in regions]):print(x.exception()) if x.exception() else None
