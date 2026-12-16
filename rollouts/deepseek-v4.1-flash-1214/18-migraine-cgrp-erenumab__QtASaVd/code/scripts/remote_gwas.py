#!/usr/bin/env python3
import subprocess, sys, time, os
URL='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000016/GCST90000016_buildGRCh37.tsv'
SIZE=393743045
def rng(s,e):
 for k in range(80):
  p=subprocess.run(['curl','-sS','--connect-timeout','10','--max-time','90','--resolve','ftp.ebi.ac.uk:443:193.62.193.165','-r',f'{s}-{e}',URL],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
  if p.returncode==0 and p.stdout:return p.stdout
  time.sleep(.25 + (k%5)/10)
 raise RuntimeError((s,e))
def chrom_at(off):
 b=rng(max(0,off-1000),min(SIZE-1,off+8000))
 lines=b.splitlines()
 for ln in lines[1:]:
  z=ln.split(b'\t',1)
  if len(z)==2 and z[0] not in [b'chromosome',b'']:
   try:int(z[0]);return int(z[0])
   except:pass
 # try later chunk
 b2=rng(off,min(SIZE-1,off+20000))
 for ln in b2.splitlines():
  z=ln.split(b'\t',1)
  if len(z)==2:
   try:return int(z[0])
   except:pass
 raise ValueError(off)
if __name__=='__main__':
 if sys.argv[1]=='sample':
  for f in [.01,.1,.2,.3,.4,.5,.6,.7,.8,.9,.99]:print(f,chrom_at(int(SIZE*f)))
