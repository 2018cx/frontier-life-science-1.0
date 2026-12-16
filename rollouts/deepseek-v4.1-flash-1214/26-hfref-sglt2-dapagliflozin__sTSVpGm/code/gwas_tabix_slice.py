#!/usr/bin/env python3
"""Fetch only chr16 pan-HFrEF GWAS records overlapping SLC5A2 using raw GWAS archive tabix index."""
import sys,gzip,struct,subprocess,os
sys.path.insert(0,'/app/analysis');import dnsfix
ip=dnsfix._query('ftp.ebi.ac.uk')[0]
base='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90654001-GCST90655000/'
items=['GCST90654628','GCST90654629','GCST90654630']
def parse_index(path):
 b=gzip.decompress(open(path,'rb').read());nref=struct.unpack('<I',b[4:8])[0];l=struct.unpack('<I',b[32:36])[0];off=36+l;refs={}
 for ref in range(1,nref+1):
  nb=struct.unpack('<I',b[4:8])[0]
  # BUG? reset offset parsing
  nb=struct.unpack('<I',b[off:off+4])[0];off+=4;bins={}
  for _ in range(nb):
   bid,nc=struct.unpack('<II',b[off:off+8]);off+=8
   cc=[]
   for j in range(nc):cc.append(struct.unpack('<QQ',b[off:off+16]));off+=16
   bins[bid]=cc
  ni=struct.unpack('<I',b[off:off+4])[0];off+=4+8*ni;refs[ref]=bins
 return refs
def reg2bins(beg,end):
 # tabix/bin spec 0-based half-open
 out=[0];e=end-1
 for k in range(1,6):
  shift=(5-k)*3
  out += list(range(1 + (beg>>(shift+14)), 1 + (e>>(shift+14))))
 # proper classic htslib algorithm:
 out=[0]
 for s in range(1,6):
  b=1+((beg-(1<<(s*3+14)))>> (s*3+14)) if beg>=(1<<(s*3+14)) else 1
  # easier from htslib: binning index uses levels with offsets
 return out
def reg2bins_htslib(beg,end):
 """Equivalent reg2bins for min_shift=14, n_lvls=5, with virtual bin offsets [0,1,9,73,585,4681]."""
 beg=max(0,beg);end-=1
 offsets=[0,1,9,73,585,4681];shifts=[26,23,20,17,14]
 out=[0]
 for start_bin,shift in zip(offsets[1:],shifts):
  # classical: idx = start + (beg>>(shift+14)? no bin number = offset + (pos>>shift))
  b0=start_bin+(beg>>shift);b1=start_bin+(end>>shift)
  out.extend(range(b0,b1+1))
 return sorted(set(out))
def curlrange(url,st,en,out):
 subprocess.run(['curl','-sS','--fail','--retry','8','--retry-delay','1','--connect-timeout','10','--max-time','120','--resolve',f'ftp.ebi.ac.uk:80:{ip}','-r',f'{st}-{en}',url,'-o',out],check=True)
def chunks_for(acc):
 tbi=base+acc+'/harmonised/'+acc+'.h.tsv.gz.tbi'
 idx=f'/tmp/{acc}.tbi';
 if not os.path.exists(idx) or os.path.getsize(idx)<1000000: curlrange(tbi,0,1600000,idx)
 try: bins=parse_index(idx)[16]
 except Exception: copy_tbi='/app/data/raw/GCST90654628.h.tsv.gz.tbi'; import shutil; shutil.copy(copy_tbi,idx); bins=parse_index(idx)[16]
 binsel=reg2bins_htslib(31483002,31490860)
 cc=sorted(set(c for bid in binsel for c in bins.get(bid,[])))
 print(acc,'selected bins',binsel,'chunks',len(cc),cc[:4],cc[-4:])
 st=min(c[0] for c in cc)>>16; st=st//65536*65536; en=(max(c[1] for c in cc)>>16)|65535; en=en+1
 # actually request from earliest byte to max end ceil to 64K
 # en already BGZF aligned exclusive; curl uses inclusive end
 raw=f'/tmp/{acc}.selected.bgz';curlrange(base+acc+'/harmonised/'+acc+'.h.tsv.gz',st,en-1,raw)
 return raw
for acc in items:
 try:
  raw=chunks_for(acc);data=gzip.decompress(open(raw,'rb').read())
  lines=data.splitlines(keepends=True);out=[]
  for l in lines:
   p=l.split(b'\t',3)
   if len(p)>=3:
    try:
     pos=int(p[1]);
     if 31470000<=pos<=31510000:out.append(l)
    except:pass
  path=f'/app/data/raw/gwas_slices/{acc}_SLC5A2_window.tsv';open(path,'wb').writelines(out)
  print('SLICE',acc,'lines',len(out),'bytes',os.path.getsize(path))
  for l in out[:2]+out[-2:]:print(l[:300])
 except Exception as e:print('FAIL',acc,type(e).__name__,e)
