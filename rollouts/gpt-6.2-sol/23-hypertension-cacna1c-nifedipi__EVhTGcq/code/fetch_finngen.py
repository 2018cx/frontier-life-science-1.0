import gzip,struct,requests,concurrent.futures,sys
from pathlib import Path
base='https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_I9_HYPTENS.gz'
def fetch(a,b):
 r=requests.get(base,headers={'Range':f'bytes={a}-{b}'},params={'range_key':a},timeout=35);r.raise_for_status();assert r.status_code==206,(r.status_code,r.headers);return r.content
p=Path('data/raw/fg_htn.tbi'); b=gzip.decompress(p.read_bytes()); assert b[:4]==b'TBI\1'
n,fmt,sc,bc,ec,meta,skip,names=struct.unpack_from('<8i',b,4); refs=b[36:36+names].strip(b'\0').decode().split('\0'); off=36+names
print(refs,fmt,sc,bc,ec,meta,skip)
name,chr_,lo,hi=("cacna1c","12",1470000,3200000) if len(sys.argv)==1 else (sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))
mins={}
for ref in refs:
 nb,=struct.unpack_from('<i',b,off);off+=4
 for _ in range(nb):
  bin_id,nch=struct.unpack_from('<Ii',b,off);off+=8
  if bin_id==37450:
   beg,end,mapped,unmapped=struct.unpack_from('<4Q',b,off); mins[ref]=(beg,end,mapped,unmapped)
  off+=16*nch
 ni,=struct.unpack_from('<i',b,off);off+=4
 if ref==chr_:
  lin=struct.unpack_from(f'<{ni}Q',b,off)
 off+=8*ni
print('rows in index',sum(v[2] for v in mins.values()))
a=lin[(lo-1)>>14]>>16; end=lin[(hi>>14)+1]>>16
print('range',a,end)
with concurrent.futures.ThreadPoolExecutor() as e:
 f0=e.submit(fetch,0,65535); f=e.submit(fetch,a,end+65535)
 def partial(d):
  out=[]
  while len(d)>18:
   size=struct.unpack_from('<H',d,16)[0]+1
   if size>len(d):break
   out.append(gzip.decompress(d[:size]));d=d[size:]
  return b''.join(out).decode()
 header=partial(f0.result()).splitlines()[0]; print(header)
 lines=[]
 for line in partial(f.result()).split('\n')[1:-1]:
  chrom,pos,*_=line.split('\t',2)
  if chrom==chr_ and lo<=int(pos)<=hi:lines.append(line)
 Path(f'data/raw/fg_htn_{name}.tsv').write_text('\n'.join([header]+lines)+'\n');print('locus',len(lines),lines[:1],lines[-1:])
