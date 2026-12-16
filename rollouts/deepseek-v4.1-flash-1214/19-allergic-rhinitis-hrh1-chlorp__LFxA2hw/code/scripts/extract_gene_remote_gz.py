#!/usr/bin/env python3
import sys,os,time,zlib,argparse,concurrent.futures,json,numpy as np
sys.path.insert(0,os.path.dirname(__file__));import dns_bootstrap;dns_bootstrap.install()
import requests
def head(url):
 for a in range(10):
  try:
   r=requests.head(url,timeout=30);r.raise_for_status();return int(r.headers['content-length'])
  except Exception:
   if a==9:raise
   time.sleep(min(30,2**a))
def fetch(url,off,n):
 end=min(total-1,off+n-1);want=end-off+1
 for a in range(10):
  try:
   r=requests.get(url,headers={'Range':f'bytes={off}-{end}'},timeout=(20,80))
   if r.status_code in (429,500,502,503,504):raise IOError('HTTP '+str(r.status_code))
   r.raise_for_status()
   if len(r.content)!=want:raise IOError('short')
   return r.content
  except Exception:
   if a==9:raise
   time.sleep(min(45,2**a))
def main():
 ap=argparse.ArgumentParser();ap.add_argument('url');ap.add_argument('gene');ap.add_argument('out');a=ap.parse_args()
 global total;total=head(a.url);step=8*1024*1024;chunk=256*1024;threads=8;dec=zlib.decompressobj(31);buf=b'';target=None;header=None;downloaded=0;t0=time.time()
 for start in range(0,total,step):
  end=min(total,start+step);offs=list(range(start,end,chunk))
  with concurrent.futures.ThreadPoolExecutor(max_workers=threads) as ex: pieces=list(ex.map(lambda o:fetch(a.url,o,chunk),offs))
  for b in pieces:
   downloaded+=len(b);out=dec.decompress(b);buf+=out
   while b'\n' in buf:
    line,buf=buf.split(b'\n',1)
    if header is None: header=line.decode().split(',')[1:-1]
    else:
     if line.startswith(('"'+a.gene+'",').encode()) or line.startswith((a.gene+',').encode()):
      target=line.decode();break
   if target:break
  print(f'{downloaded/1048576:.1f}/{total/1048576:.1f} MiB {downloaded/1024/(time.time()-t0):.0f} KiB/s',flush=True)
  if target or dec.eof:break
 if not target:raise SystemExit('target not found')
 vals=np.array([float(x) for x in target.split(',')[1:]])
 rec={'url':a.url,'gene':a.gene,'n_cells':len(vals),'nonzero':int((vals>0).sum()),'pct_positive':float(100*(vals>0).mean()),'mean':float(vals.mean()),'median':float(np.median(vals)),'p90':float(np.quantile(vals,.90)),'p95':float(np.quantile(vals,.95)),'p99':float(np.quantile(vals,.99)),'max':float(vals.max()),'compressed_bytes_read':downloaded,'file_bytes':total}
 print(json.dumps(rec,indent=2));json.dump(rec,open(a.out,'w'),indent=2)
if __name__=='__main__':main()
