#!/usr/bin/env python3
"""Stream the full eQTLGen cis-eQTL file and retain all rows for one gene."""
import sys,zlib,time
sys.path.insert(0,'/app/analysis')
from net_dns import install
install()
import requests
url,out,gene=sys.argv[1:4]
want=gene.encode()
r=requests.get(url,stream=True,timeout=600,headers={'User-Agent':'IL4R-evidence-analysis/1.0'})
r.raise_for_status()
total=int(r.headers.get('content-length',0)); got=0
d=zlib.decompressobj(16+zlib.MAX_WBITS); buf=b''; n=0; header=None; t=time.time()
with open(out,'wb') as fh:
 for chunk in r.iter_content(4*1024*1024):
  got+=len(chunk); buf+=d.decompress(chunk)
  lines=buf.split(b'\n'); buf=lines.pop()
  for line in lines:
   if header is None:
    header=line; fh.write(line+b'\n'); continue
   # Gene is field 8 and symbol field 9; exact symbol avoids prefix matches.
   f=line.split(b'\t',9)
   if len(f)>8 and (f[7]==want or f[8]==want):
    fh.write(line+b'\n'); n+=1
  if int(got/100e6)!=int((got-len(chunk))/100e6):
   print(f'compressed_MB={got/1e6:.0f}/{total/1e6:.0f} rows={n} sec={time.time()-t:.0f}',flush=True)
r.close()
print(f'DONE compressed_bytes={got} rows={n} sec={time.time()-t:.0f}',flush=True)
