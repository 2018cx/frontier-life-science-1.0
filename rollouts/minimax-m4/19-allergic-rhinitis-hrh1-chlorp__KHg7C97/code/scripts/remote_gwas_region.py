#!/usr/bin/env python3
"""Extract a sorted genomic region from a large uncompressed GWAS summary-statistics file using HTTP byte ranges."""
import subprocess,sys,io
import pandas as pd
URL=sys.argv[1]; CHR=str(sys.argv[2]); START=int(sys.argv[3]); END=int(sys.argv[4]); OUT=sys.argv[5]
SIZE=int(sys.argv[6])
CHUNK=65536
DOH='https://1.1.1.1/dns-query'
def fetch(a,b):
 p=subprocess.run(['curl','-sSL','--fail','--retry','5','--retry-delay','1','--max-time','120','--doh-url',DOH,'-r',f'{a}-{b}',URL],capture_output=True)
 if p.returncode: raise RuntimeError(p.stderr.decode()[-500:])
 return p.stdout
def key(chrom,pos):
 try: c=int(chrom)
 except ValueError: c={'X':23,'Y':24,'MT':25}.get(chrom,99)
 return (c,pos)
def line_at(offset):
 b=fetch(offset,min(SIZE-1,offset+CHUNK-1))
 i=b.find(b'\n')
 if i<0: return None
 j=b.find(b'\n',i+1)
 if j<0: return None
 line=b[i+1:j].decode()
 f=line.split('\t')
 if len(f)<3: return None
 try: return key(f[1],int(f[2]))
 except ValueError: return None
def lower_bound(target):
 lo,hi=0,SIZE-1
 while lo<hi:
  mid=(lo+hi)//2; k=line_at(mid)
  if k is None: hi=mid
  elif k<target: lo=mid+1
  else: hi=mid
 return lo
a=lower_bound(key(CHR,START)); b=lower_bound(key(CHR,END))
# Add margins to tolerate line boundaries and nearby indels.
a=max(0,a-200000); b=min(SIZE-1,b+200000)
data=fetch(a,b)
# Drop partial first/last lines.
i=data.find(b'\n'); j=data.rfind(b'\n')
data=data[i+1:j]
head=fetch(0,20000).split(b'\n',1)[0]+b'\n'
open(OUT,'wb').write(head+data)
print('byte_offsets',a,b,'bytes',len(data),'output',OUT)
