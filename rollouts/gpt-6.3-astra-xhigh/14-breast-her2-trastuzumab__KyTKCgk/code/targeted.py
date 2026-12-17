from parts import *
import pandas as pd,numpy as np,sys,bisect,csv
from functools import lru_cache
R=Path('raw');O=Path('out')
@lru_cache(None)
def size(name):return files[name]['size']

def block(name,start,end):
 start=max(int(start),0);end=min(int(end),size(name)); x=files[name]; cache=R/(name+'.chunks');buf=b''
 if cache.exists():
  with cache.open('rb') as f:f.seek(start);buf=f.read(end-start)
 if len(buf)!=end-start or b'\x00' in buf:
  for k in range(6):
   try:
    r=requests.get(x['download_url'],headers={'Range':f'bytes={start}-{end-1}'},timeout=65);assert r.status_code==206 and len(r.content)==end-start
    buf=r.content;break
   except Exception:
    if k==5:raise
    time.sleep(1)
 with (O/'ranges.tsv').open('a') as log: print(name,start,end,hashlib.sha256(buf).hexdigest(),sep='\t',file=log)
 return buf

def lookup(name,ids,allids,offset,typical,window,limit=7):
 ranks={g:i for i,g in enumerate(allids)};sizef=size(name);out={}
 def get(key):
  pos=offset+(sizef-offset)*ranks[key]/len(allids);span=window
  for step in range(limit):
   left=max(0,int(pos-span));right=min(sizef,int(pos+span+typical));b=block(name,left,right);start=b.find(b'\n'+key.encode()+b',')
   if start>=0:
    end=b.find(b'\n',start+1)
    if end>0:return key,b[start+1:end+1]
   loc=b.find(b'\n');index=b[loc+1:].split(b',',1)[0].decode();
   if index in ranks:
    pos=min(sizef-typical,max(offset,left+loc+(ranks[key]-ranks[index])*typical));span=window
   else:span*=2
  raise ValueError(key)
 with ThreadPoolExecutor(7) as pool:
  for key,v in pool.map(get,ids):out[key]=v
 return out

def chronos():
 name='CRISPRGeneEffect.csv';models=pd.read_csv(R/'Model.csv').query('OncotreePrimaryDisease=="Invasive Breast Carcinoma"');ids=sorted(set(pd.read_csv(R/'CRISPRScreenMap.csv').ModelID));subset=sorted(set(ids)&set(models.ModelID));head=block(name,0,300000).split(b'\n')[0]+b'\n'
 rows=lookup(name,subset,ids,len(head),364000,95000)
 with (R/'CRISPR_breast.csv').open('wb') as f:
  f.write(head)
  for i in subset:assert rows[i].count(b',')==head.count(b',');f.write(rows[i])
 print('Chronos complete',len(rows),flush=True)
if __name__=='__main__' and sys.argv[1]=='chronos':chronos()

def guided(lib):
 name=lib+'RawReadcounts.csv';g=pd.read_csv(R/(lib+'GuideMap.csv'));m=g[g.UsedByChronos&(g.nAlignments==1)].set_index('sgRNA');p=pd.to_numeric(m.GenomeAlignment.str.extract('^chr17_(\\d+)_',expand=False));near=m.loc[(p-39712000).abs()<=250000];ids=set(near.index)
 # Deterministic background independent of breast read counts: first 30k library rows.
 # Include every ERBB2 guide, and supplement for local control coverage.
 n={'Avana':435000000,'KY':200000000}[lib]
 path=R/(name+'.chunks');dest=R/(lib+'_counts.csv');sm=pd.read_csv(R/'ScreenSequenceMap.csv');models=pd.read_csv(R/'Model.csv').query('OncotreePrimaryDisease=="Invasive Breast Carcinoma"');seqs=sm[(sm.Library==lib)&(sm.ModelID.isin(models.ModelID)|sm.ModelID.eq('pDNA'))].SequenceID
 if not path.exists():
  with path.open('wb') as h:
   for start in range(0,n,chunk):h.write(block(name,start,start+chunk))
 with path.open('rb') as f:
  head=f.readline();cols=next(csv.reader([head.decode()]));idx=[0]+[cols.index(c) for c in seqs];local={};rows=[];h=hashlib.sha256(head)
  for k in range(1,100000):
   line=f.readline()
   if f.tell()>n or not line:break
   assert b'\0' not in line
   h.update(line);key=line.split(b',',1)[0].decode()
   if key in ids:local[key]=line
   if k<=30000 and key not in ids: rows.append(line)
  print(lib,'prefix through',f.tell()-len(line),h.hexdigest(),len(local),flush=True)
 if lib=='Avana':local.update(lookup(name,sorted(ids-set(local)),sorted(set(g.sgRNA)),len(head),13900,40000))
 elif lib=='KY':
  if (O/'ky_extra.tsv').exists():
   for line in open(O/'ky_extra.tsv','rb'):
    key=line.split(b',',1)[0].decode();assert key in ids;local[key]=line
 assert set(local)==ids, 'Incomplete local controls; obtain extra KY rows with ky_local.py'
 print(lib,'local',near.loc[list(local)].Gene.value_counts().to_dict(),flush=True)
 with dest.open('w') as w:
  write=csv.writer(w);write.writerow([cols[i] for i in idx]);
  for line in rows+[local[i] for i in sorted(local)]:
   x=line.rstrip().split(b',');assert len(x)==len(cols);write.writerow([x[i].decode() for i in idx])
 print('saved',dest,flush=True)
if __name__=='__main__' and sys.argv[1] in ('Avana','KY'):guided(sys.argv[1])
