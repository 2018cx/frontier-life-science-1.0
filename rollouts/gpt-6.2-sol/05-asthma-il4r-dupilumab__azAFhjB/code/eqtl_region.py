import gzip,struct,os,pathlib,concurrent.futures
from ranges import fetch_range
P=pathlib.Path('/app/data/raw'); base='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/'
START,STOP=26313461,28365558

def chunks(idx):
 f=gzip.open(idx,'rb'); assert f.read(4)==b'TBI\1'; get=lambda fmt:struct.unpack('<'+fmt,f.read(struct.calcsize('<'+fmt)))
 n_ref,fmt,c1,c2,c3,meta,skip,ln=get('8i'); names=f.read(ln).decode().strip('\x00').split('\x00'); assert len(names)==n_ref
 bins={0}
 for l,s in [(1,26),(9,23),(73,20),(585,17),(4681,14)]:bins.update(range(l+(START>>s),l+((STOP-1)>>s)+1))
 for name in names:
  n,=get('i'); xx=[]
  for j in range(n):
   b,k=get('Ii'); rows=[get('QQ') for _ in range(k)];
   if b in bins:xx.extend(rows)
  n,=get('i'); linear=get(str(n)+'Q')
  if name=='16':
   low=linear[START>>14]; xx=[(max(a,low),b) for a,b in xx if b>low]; xx.sort(); print(idx,'chunk span',(xx[0][0]>>16),(max(b for a,b in xx)>>16), 'chunks',len(xx),flush=True);return xx

def run(s,d):
 import pysam
 idx=P/(d+'.tbi');u=f'{base}{s}/{d}/{d}.all.tsv.gz'; xx=chunks(idx)
 block=262144; intervals=sorted([(0,block-1)]+[(a//65536,(b//65536)+65536) for a,b in xx]); merged=[]
 for a,b in intervals:
  if merged and a<=merged[-1][1]+1: merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
  else: merged.append((a,b))
 print(d,merged,'bytes',sum(b-a+1 for a,b in merged),flush=True)
 tasks=[(i,min(b,i+block-1)) for a,b in merged for i in range(a,b+1,block)]
 local=P/(d+'.sparse.bgz'); out=P/(d+'.locus.tsv.gz');
 def get(t):return t[0],*fetch_range(u,*t)
 with open(local,'wb') as o,concurrent.futures.ThreadPoolExecutor(5) as ex:
  for i,dat,size in ex.map(get,tasks):o.seek(i);o.write(dat)
  o.seek(size-28);o.write(fetch_range(u,size-28,size-1)[0])
 with pysam.TabixFile(str(local),index=str(idx)) as f,gzip.open(out,'wt') as g:
  h=gzip.open(local,'rt').readline();g.write(h);print(d,h.strip(),flush=True)
  n=0
  for row in f.fetch('16',START,STOP):g.write(row+'\n');n+=1
  print(d,n,flush=True)
 local.unlink()
if __name__=='__main__':
 import sys
 d=sys.argv[1]; run({'QTD000271':'QTS000015','QTD000454':'QTS000026','QTD000584':'QTS000035','QTD000356':'QTS000015'}[d],d)
