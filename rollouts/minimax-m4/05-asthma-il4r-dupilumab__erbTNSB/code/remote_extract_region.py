#!/usr/bin/env python3
"""Extract a coordinate window from a sorted, uncompressed remote TSV using HTTP ranges."""
import sys,time,io
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
url,size,chrom,start,end,out=sys.argv[1],int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),int(sys.argv[5]),sys.argv[6]
S=requests.Session(); S.headers['User-Agent']='IL4R-evidence-analysis/1.0'

def get_range(a,b):
    last=None
    for i in range(10):
        try:
            r=S.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=180)
            if r.status_code not in (206,200): raise RuntimeError(f'HTTP {r.status_code}')
            return r.content
        except Exception as e:
            last=e; time.sleep(1+i)
    raise last

def key(line):
    f=line.split(b'\t')
    if len(f)<3 or f[1]==b'chromosome': return (-1,-1)
    return (int(f[1]),int(f[2]))

def line_at(off):
    if off<=0:
        b=get_range(0,131071); lines=b.split(b'\n'); return lines[1]
    b=get_range(off,min(size-1,off+131071)); lines=b.split(b'\n')
    # arbitrary offsets start in a line; lines[1] is the first complete row
    return lines[1]

def first_ge(target):
    lo,hi=0,size-1
    while lo<hi:
        mid=(lo+hi)//2
        k=key(line_at(mid))
        if k<target: lo=mid+1
        else: hi=mid
    return lo
lo=first_ge((int(chrom),start)); hi=first_ge((int(chrom),end+1))
print('byte_bounds',lo,hi,'bytes',hi-lo)
# Include a little context on both sides to ensure the boundary rows are complete.
a=max(0,lo-131072); b=min(size-1,hi+131072)
data=get_range(a,b)
lines=data.split(b'\n')
# first chunk is partial unless a==0
start_i=1
header=None
if a==0:
    header=lines[0]; start_i=1
rows=[]; seen=set()
for line in lines[start_i:]:
    f=line.split(b'\t')
    if len(f)<3: continue
    try: c,p=int(f[1]),int(f[2])
    except: continue
    if c==int(chrom) and start<=p<=end and line not in seen:
        rows.append(line); seen.add(line)
if header is None:
    # retrieve header separately
    header=get_range(0,131071).split(b'\n')[0]
with open(out,'wb') as fh:
    fh.write(header+b'\n')
    for line in rows: fh.write(line+b'\n')
print('rows',len(rows),'saved',out)
