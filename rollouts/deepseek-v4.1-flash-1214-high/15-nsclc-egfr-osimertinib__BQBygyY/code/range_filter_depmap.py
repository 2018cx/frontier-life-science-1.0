import requests,csv,io,os,time
from concurrent.futures import ThreadPoolExecutor,as_completed
OUT='/app/analysis/raw'; BASE='https://ndownloader.figshare.com/files/'
jobs={
 'effects':{'fid':'51064667','total':428678699,'size':5_000_000},
 'mutations':{'fid':'51065732','total':338945382,'size':5_000_000},
}
genes=['EGFR (1956)','ERBB2 (2064)','KRAS (3845)','BRAF (673)','PIK3CA (5290)','MTOR (2475)','RB1 (5925)','TP53 (7157)']
def get_range(url,s,e):
 for attempt in range(4):
  try:
   r=requests.get(url,headers={'Range':f'bytes={s}-{e}'},timeout=180)
   r.raise_for_status(); return r.content
  except Exception:
   if attempt==3: raise
   time.sleep(1)
def run(kind):
 cfg=jobs[kind]; url=BASE+cfg['fid']; total=cfg['total']; size=cfg['size']; ranges=[]
 for s in range(0,total,size): ranges.append((s,min(total-1,s+size-1)))
 def one(i,se):
  s,e=se; b=get_range(url,s,e)
  if s>0:
   k=b.find(b'\n'); b=b[k+1:] if k>=0 else b''
  if e<total-1:
   k=b.rfind(b'\n'); b=b[:k] if k>=0 else b''
  txt=b.decode('utf-8'); reader=csv.reader(io.StringIO(txt)); rows=[]
  if i==0:
   header=next(reader)
   if kind=='effects': ix=[header.index(g) for g in genes]; head=['ModelID']+genes
   else: hi=header.index('HugoSymbol'); head=header
  for row in reader:
   if kind=='effects':
    if len(row)>max(ix):rows.append([row[0]]+[row[j] for j in ix])
   else:
    if len(row)>hi and row[hi]=='EGFR':rows.append(row)
  p=f'{OUT}/.range_{kind}_{i}.csv'
  with open(p,'w',newline='') as f:
   w=csv.writer(f);w.writerows(rows)
  return i,header if i==0 else None,len(rows),len(b)
 t=time.time(); results=[]
 with ThreadPoolExecutor(max_workers=8) as ex:
  fs=[ex.submit(one,i,se) for i,se in enumerate(ranges)]
  for f in as_completed(fs):results.append(f.result())
 results.sort(); header=next(x[1] for x in results if x[1] is not None)
 outname='depmap_selected_gene_effect.csv' if kind=='effects' else 'depmap_egfr_mutations.csv'
 head=['ModelID']+genes if kind=='effects' else header
 with open(OUT+'/'+outname,'w',newline='') as out:
  w=csv.writer(out);w.writerow(head)
  for i,*_ in results:
   with open(f'{OUT}/.range_{kind}_{i}.csv',newline='') as f:
    for row in csv.reader(f):w.writerow(row)
   os.remove(f'{OUT}/.range_{kind}_{i}.csv')
 print(kind,'chunks',len(ranges),'rows',sum(x[2] for x in results),'bytes',sum(x[3] for x in results),'sec',round(time.time()-t,1))
for kind in jobs:run(kind)
