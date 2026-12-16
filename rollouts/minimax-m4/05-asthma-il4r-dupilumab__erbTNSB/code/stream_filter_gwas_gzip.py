#!/usr/bin/env python3
"""Stream a gzip-compressed GWAS file and retain one chromosome window."""
import sys,zlib,time
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
url,out,chrom,start,end=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5])
chrom_col=(sys.argv[6] if len(sys.argv)>6 else 'CHR').encode()
pos_col=(sys.argv[7] if len(sys.argv)>7 else 'BP').encode()
r=requests.get(url,stream=True,timeout=600,headers={'User-Agent':'IL4R-evidence-analysis/1.0'});r.raise_for_status()
total=int(r.headers.get('content-length',0));got=0;d=zlib.decompressobj(16+zlib.MAX_WBITS);buf=b'';header=None;ci=pi=None;n=0;t=time.time()
with open(out,'wb') as fh:
 for chunk in r.iter_content(4*1024*1024):
  got+=len(chunk);buf+=d.decompress(chunk);lines=buf.split(b'\n');buf=lines.pop()
  for line in lines:
   if header is None:
    header=line;fh.write(line+b'\n');f=line.split(b'\t') if b'\t' in line else line.split();ci=f.index(chrom_col);pi=f.index(pos_col);continue
   f=line.split(b'\t') if b'\t' in line else line.split()
   if len(f)<=max(ci,pi):continue
   try:c=int(f[ci]);p=int(f[pi])
   except:continue
   if str(c)==chrom and start<=p<=end:fh.write(line+b'\n');n+=1
  if int(got/100e6)!=int((got-len(chunk))/100e6):print(f'compressed_MB={got/1e6:.0f}/{total/1e6:.0f} rows={n} sec={time.time()-t:.0f}',flush=True)
r.close();print(f'DONE compressed_bytes={got} rows={n} sec={time.time()-t:.0f}',flush=True)
