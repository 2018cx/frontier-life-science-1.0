import csv, hashlib, io, json, os, time
from concurrent.futures import ThreadPoolExecutor, as_completed
import pandas as pd, requests

SPECS={
 'raw':{'url':'https://ndownloader.figshare.com/files/51064568','size':1038109201,'header_file':'/app/data/depmap/raw_first1mb.bin'},
 'logfold':{'url':'https://ndownloader.figshare.com/files/51063578','size':3400393731,'header_file':'/app/data/depmap/logfold_first1mb.bin'},
}
g=pd.read_csv('/app/data/depmap/AvanaGuideMap.csv')
u=g[g.UsedByChronos==True].reset_index(drop=True)
selected_genes=['BUB1','ABCG8','ACCSL','ACTL7A','ADAD1','AAMP','AARS1','ABCE1','ACO2']
targets=u.index[u.Gene.str.split(' (',regex=False).str[0].isin(selected_genes)].tolist()
assert len(targets)==36, len(targets)
target_guides=u.loc[targets,'sgRNA'].tolist()

def get_range(url,start,end):
 for attempt in range(7):
  try:
   r=requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=240)
   r.raise_for_status(); cr=r.headers.get('Content-Range','')
   if r.status_code!=206 or not cr.startswith(f'bytes {start}-{end}/'): raise RuntimeError((r.status_code,cr))
   if len(r.content)!=end-start+1: raise RuntimeError('length')
   return r.content
  except Exception:
   if attempt==6: raise
   time.sleep(2**attempt)

def extract(kind,spec):
 b=open(spec['header_file'],'rb').read(); header_end=b.index(b'\n')+1
 header=next(csv.reader([b[:header_end].decode().strip()]))
 nrows=len(u); span=spec['size']-header_end
 results={}; provenance=[]
 for idx in targets:
  pred=header_end+idx*span/nrows
  radius=3*1024*1024
  for attempt in range(5):
   start=max(0,int(pred-radius)); end=min(spec['size']-1,int(pred+radius+200000))
   data=get_range(spec['url'],start,end)
   if start>0: data=data[data.index(b'\n')+1:]
   if end<spec['size']-1: data=data[:data.rfind(b'\n')+1]
   found={}
   context=[]
   for row in csv.reader(io.StringIO(data.decode())):
    if not row: continue
    if row[0]==u.loc[idx,'sgRNA']:
     if len(row)!=len(header): raise RuntimeError(f'{kind} bad cols {len(row)} vs {len(header)}')
     found['row']=row
    if len(context)<3 and row[0] < u.loc[idx,'sgRNA']: context=[row[0]]
    elif len(context)<6 and (not context or context[-1]!=row[0]): context.append(row[0])
   if found:
    results[idx]=found['row']; provenance.append({'kind':kind,'row_index':idx,'sgRNA':u.loc[idx,'sgRNA'],'predicted_offset':pred,'range_start':start,'range_end':end,'context_guides':context[-6:]}); break
   radius*=4
  else: raise RuntimeError(f'not found {kind} {idx}')
 out=f'/app/analysis/results/{kind}_selected_guides.csv'
 with open(out,'w',newline='') as f:
  w=csv.writer(f); w.writerow(header)
  for idx in targets: w.writerow(results[idx])
 sha=hashlib.sha256(open(out,'rb').read()).hexdigest()
 print(kind,'extracted',len(results),'rows','sha256',sha,flush=True)
 return {'kind':kind,'file':out,'sha256':sha,'targets':provenance}

with ThreadPoolExecutor(max_workers=2) as ex:
 futs=[ex.submit(extract,k,s) for k,s in SPECS.items()]
 out=[f.result() for f in as_completed(futs)]
open('/app/analysis/results/selected_guide_extraction_provenance.json','w').write(json.dumps(out,indent=2))
