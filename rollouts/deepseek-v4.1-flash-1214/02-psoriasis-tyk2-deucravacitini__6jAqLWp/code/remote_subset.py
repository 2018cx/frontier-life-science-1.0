import argparse, requests, time
import net
net.install()
parser=argparse.ArgumentParser()
parser.add_argument('url'); parser.add_argument('chrom',type=int); parser.add_argument('start',type=int); parser.add_argument('end',type=int); parser.add_argument('out')
a=parser.parse_args()
s=requests.Session()
h=s.head(a.url,timeout=30); size=int(h.headers['content-length'])
block=4096

def get_range(lo,hi):
 for _ in range(6):
  try:
   r=s.get(a.url,headers={'Range':f'bytes={lo}-{hi}'},timeout=30); r.raise_for_status(); return r.content
  except Exception: time.sleep(.5)
 raise RuntimeError((lo,hi))

def locator(off):
 if off<=0: off=0
 lo=max(0,off-1); b=get_range(lo,min(size-1,off+block))
 # Find first full record after offset, plus line containing the offset if it begins at lo.
 i=b.find(b'\n')
 if i<0: return None
 # For offsets inside a line, the next line begins after first newline.
 if off>lo:
  i=b.find(b'\n',i+1)
  if i<0:return None
 j=b.find(b'\n',i+1)
 if j<0:return None
 parts=b[i+1:j].decode().split('\t')
 try:return int(parts[0]),int(parts[1])
 except:return None

def lower_bound(target):
 lo,hi=0,size
 while hi-lo>1:
  mid=(lo+hi)//2
  x=locator(mid)
  if x is None: lo=mid; continue
  if x<target: lo=mid
  else: hi=mid
 return lo
# narrow to start of desired chromosome and then position
c0=lower_bound((a.chrom,-1))
# Establish likely chromosome end as lower bound of next chromosome.
c1=lower_bound((a.chrom+1,-1))
def pos_lower_bound_region(lo0,hi0,p):
 lo,hi=lo0,hi0
 while hi-lo>1:
  mid=(lo+hi)//2; x=locator(mid)
  if x is None or x<(a.chrom,p): lo=mid
  else: hi=mid
 return lo
p0=pos_lower_bound_region(c0,c1,a.start)
p1=pos_lower_bound_region(p0,c1,a.end+1)
data=get_range(p0,p1+block)
# trim to complete same-chromosome records within [start,end]
lines=data.splitlines(); selected=[]
for line in lines:
 try:
  z=line.decode().split('\t'); ch=int(z[0]); pos=int(z[1])
 except: continue
 if ch==a.chrom and a.start<=pos<=a.end: selected.append(line)
open(a.out,'wb').write(b'\n'.join(selected)+b'\n')
print({'size':size,'chrom_offsets':[c0,c1],'position_offsets':[p0,p1],'records':len(selected),'output_bytes':sum(len(x)+1 for x in selected)})
