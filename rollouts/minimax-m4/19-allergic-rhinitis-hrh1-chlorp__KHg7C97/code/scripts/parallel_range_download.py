#!/usr/bin/env python3
import os,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
url,out,size=sys.argv[1],sys.argv[2],int(sys.argv[3]); chunk=int(sys.argv[4]) if len(sys.argv)>4 else 20*1024*1024
parts=out+'.parts'; os.makedirs(parts,exist_ok=True)
jobs=[]
for i,a in enumerate(range(0,size,chunk)):
 b=min(size-1,a+chunk-1); p=f'{parts}/{i:05d}.part'; jobs.append((i,a,b,p))
def run(j):
 i,a,b,p=j
 if os.path.exists(p) and os.path.getsize(p)==b-a+1: return i,'cached',os.path.getsize(p)
 for attempt in range(20):
  q=subprocess.run(['curl','-sSL','--fail','--max-time','300','--doh-url','https://1.1.1.1/dns-query','-r',f'{a}-{b}','-o',p,url],capture_output=True)
  if q.returncode==0 and os.path.getsize(p)==b-a+1: return i,'ok',os.path.getsize(p)
 return i,'FAIL',os.path.getsize(p) if os.path.exists(p) else -1
with ThreadPoolExecutor(max_workers=8) as ex:
 for r in ex.map(run,jobs): print(r,flush=True)
if all(os.path.exists(p) and os.path.getsize(p)==b-a+1 for _,a,b,p in jobs):
 with open(out,'wb') as w:
  for _,a,b,p in jobs:
   with open(p,'rb') as r: w.write(r.read())
 print('assembled',out,os.path.getsize(out))
