from pathlib import Path
import requests, pandas as pd, numpy as np, re, bisect, os
from concurrent.futures import ThreadPoolExecutor
D=Path('/app/data/raw'); T=Path('/app/analysis/tables'); p=D/'gene_effect.tmp'; urls=['https://ndownloader.figshare.com/files/51064667','https://api.figshare.com/v2/file/download/51064667']; size=428678699
m=pd.read_csv(D/'model.csv'); m=m[m.OncotreePrimaryDisease.eq('Invasive Breast Carcinoma') & m.EngineeredModel.isna() & m.CCLEName.notna()]; targets=set(m.ModelID.str.slice(4).astype(int)); print('targets',len(targets),flush=True)
S=T/'depmap_ge_sparse.csv'; cache=D/'target_ranges';cache.mkdir(exist_ok=True)
with open(p,'rb') as f: h=f.readline(); prefix=f.read(p.stat().st_size-len(h)).rsplit(b'\n',1)[0]+b'\n'
genes=['PRMT5','WDR77','RB1','ESR1','MTAP','EEF2','RPA3','PCNA','RPL5']; ii=[(i,n.decode().split(' (')[0]) for i,n in enumerate(h.rstrip().split(b',')) if n.decode().split(' (')[0] in genes]; N=len(h.rstrip().split(b',')); rows={}; anchors=[]
def parse(blob,start,first=False):
 matches=list(re.finditer(rb'(?m)^ACH-([0-9]{6}),',blob)); stop=blob.rfind(b'\n'); result=[]
 for match in matches:
  k=int(match[1]); pos=start+match.start(); result.append((k,pos));
  if k in targets and match.start()<stop:
   line=blob[match.start():blob.index(b'\n',match.start())].split(b',')
   if len(line)==N:rows[k]=[line[0].decode()]+[line[i].decode() for i,_ in ii]
 if result: anchors.extend(result)
parse(prefix,len(h),True)
for f in list((D/'ranges/gene_effect.csv').glob('*'))+list(cache.glob('*')):
 try:parse(f.read_bytes(),int(f.name.split('-')[0]))
 except Exception as e:print(f,e)
def load(z):
 lo,hi=z
 for attempt in range(4):
  try:
   r=requests.get(urls[attempt%2],headers={'Range':f'bytes={lo}-{hi-1}'},timeout=(10,35)); assert r.status_code==206 and len(r.content)==hi-lo,(r.status_code,r.headers.get('Content-Range'));(cache/f'{lo}-{hi}').write_bytes(r.content);return lo,r.content
  except Exception as e:print('error',z,attempt,str(e)[:200],flush=True)
 return lo,b''
def report():
 pd.DataFrame(list(rows.values()),columns=['ModelID']+[x[1] for x in ii]).sort_values('ModelID').to_csv(S,index=False)
 print('matched',len(rows),'known anchor count',len(set(anchors)),'outcomes available',flush=True)
for turn in range(9):
 report(); ordered=sorted(set(anchors+[(3000,size)])); keys=[a for a,b in ordered]; tasks=[]; missing=[]
 spans={}
 for x in sorted(targets-rows.keys()):
  i=bisect.bisect_left(keys,x)
  if not (0<i<len(keys)):continue
  a,b=ordered[i-1];c,d=ordered[i]
  if c==x: lo,hi=d,min(d+650000,size)
  elif d-b<520000:continue # adjacent observed rows (allowance checked using actual known line lengths below)
  else:
   lo=max(b,int(b+(d-b)*(x-a)/(c-a))-375000);hi=min(d,int(b+(d-b)*(x-a)/(c-a))+650000)
   if hi-lo < 750000:lo=max(b,hi-750000);hi=min(d,lo+750000)
  spans[(lo,hi)]=1
 for lo,hi in sorted(spans):
  if tasks and lo<tasks[-1][1] and hi-tasks[-1][0]<2300000: tasks[-1]=(tasks[-1][0],max(tasks[-1][1],hi))
  else:tasks.append((lo,hi))
 print('round',turn,len(tasks),round(sum(hi-lo for lo,hi in tasks)/1e6,1),flush=True)
 if not tasks:break
 with ThreadPoolExecutor(24) as e:
  for f in __import__('concurrent').futures.as_completed([e.submit(load,x) for x in tasks]):
   lo,raw=f.result();parse(raw,lo);report()
report()
