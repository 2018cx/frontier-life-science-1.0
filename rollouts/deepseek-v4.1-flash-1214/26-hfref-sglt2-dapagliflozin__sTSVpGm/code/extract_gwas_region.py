#!/usr/bin/env python3
"""Extract a genomic window from a remotely hosted BGZF file via HTTP ranges and tabix-derived virtual offsets."""
import sys,os,json,gzip,struct,zlib,subprocess,time
sys.path.insert(0,'/app/analysis');import dnsfix
dnsfix.install()
import requests
IP=dnsfix._query('ftp.ebi.ac.uk')[0]
BASE='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
ACCS=['GCST90654628','GCST90654629','GCST90654630']
WINDOWS={'SLC5A2':(31300000,31700000),'SLC5A1':(31900000,32400000)}
def parse_tbi(raw):
 b=gzip.decompress(raw);nref=struct.unpack('<I',b[4:8])[0];l=struct.unpack('<I',b[32:36])[0];off=36+l;refs={}
 for ref in range(1,nref+1):
  nb=struct.unpack('<I',b[off:off+4])[0];off+=4;d={}
  for _ in range(nb):
   bid,nc=struct.unpack('<II',b[off:off+8]);off+=8;cc=[]
   for k in range(nc):cc.append(struct.unpack('<QQ',b[off:off+16]));off+=16
   d[bid]=cc
  ni=struct.unpack('<I',b[off:off+4])[0];off+=4+8*ni;refs[ref]=d
 return refs
def reg2bins(beg,end):
 # reg2bins from tabix spec, 0-based half-open; level 0 root + each depth
 end-=1;out=[0]
 # from htslib tabix.c: min_shift=14, n_lvls=5, offsets {0,1,9,73,585,4681}
 for k,s in enumerate([26,23,20,17,14]):
  out.extend(range(1+ (0 if k==0 else 9**k-1) + (beg>>s), 1+(0 if k==0 else 9**k-1)+(end>>s)))
 return sorted(set(out))
# Instead of exact reg2bins implementation, compute chunks covering all 5 bins of coordinate; brute ensure intervals contained by range boundaries
# Use chunks for every bin that could cover pos: linear index via virtual offsets easiest: read all bins and select those whose coordinate interval intersect given range, but need coordinate mapping known: level-specific bin IDs.
def reg2bins_correct(beg,end):
 end-=1;out=[0]
 starts=[1,9,73,585,4681];shifts=[26,23,20,17,14]
 for start,sh in zip(starts,shifts):
  out.extend(range(start+(beg>>sh),start+(end>>sh)+1))
 return sorted(set(out))
def get_ranges(url,header={'Range':''}):pass
def curl_bytes(url,st,en,timeout=90):
 cmd=['curl','-sS','--fail','--retry','6','--retry-delay','1','--connect-timeout','10','--max-time',str(timeout),'--resolve',f'ftp.ebi.ac.uk:80:{IP}','-r',f'{st}-{en}',url]
 for a in range(3):
  p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
  if p.returncode==0 and len(p.stdout)==en-st+1:return p.stdout
  print('retry',url.split('/')[-1],st,len(p.stdout),flush=True);time.sleep(1)
 raise RuntimeError('range failed')
def get_url(url,maxbytes=None):
 r=requests.get(url,headers={'Accept-Encoding':'identity'},timeout=90);r.raise_for_status();return r.content if maxbytes is None else r.content[:maxbytes]
def decode_bgzf_slice(buf):
 out=[];off=0
 while off<len(buf):
  d=zlib.decompressobj(16+zlib.MAX_WBITS);data=d.decompress(buf[off:])+d.flush()
  used=len(buf[off:])-len(d.unused_data)
  if used<=0:break
  out.append(data);off+=used
 return b''.join(out)
def main():
 outdir='/app/data/raw/gwas_windows';os.makedirs(outdir,exist_ok=True)
 for acc in ACCS:
  tbi_url=BASE+'GCST90654001-GCST90655000/'+acc+'/harmonised/'+acc+'.h.tsv.gz.tbi'
  try:rawtbi=get_url(tbi_url);refs=parse_tbi(rawtbi)
  except Exception as e:print('TBI fail',acc,e);continue
  url=BASE+'GCST90654001-GCST90655000/'+acc+'/harmonised/'+acc+'.h.tsv.gz'
  for gname,(lo,hi) in WINDOWS.items():
   bins=reg2bins_correct(lo-1,hi);cc=sorted(set(c for b in bins for c in refs[16].get(b,[])))
   if not cc:print('NO CHUNKS',acc,gname,bins);continue
   # include the full BGZF blocks bounded by exact virtual offsets
   first=min(c[0] for c in cc)>>16; last=max(c[1] for c in cc)>>16
   st=first//65536*65536; en=((last)//65536+1)*65536
   print(acc,gname,'bins',len(bins),'chunks',len(cc),'span',st,en,en-st,flush=True)
   buf=curl_bytes(url,st,en-1,180);data=decode_bgzf_slice(buf);ls=[]
   for l in data.splitlines():
    p=l.split(b'\t',4)
    if len(p)>=2 and p[0] in (b'16',b'chr16'):
     try:
      pos=int(p[1]);
      if lo<=pos<=hi:ls.append(l+b'\n')
     except:pass
   path=f'{outdir}/{acc}_{gname}_{lo}-{hi}.tsv';open(path,'wb').writelines(ls);print('WROTE',path,len(ls),flush=True)
if __name__=='__main__':main()
