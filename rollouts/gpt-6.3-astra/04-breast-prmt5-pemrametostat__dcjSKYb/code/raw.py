import pandas as pd,requests,concurrent.futures as cf,io,numpy as np
m=pd.read_csv('46486231_api');seq=sorted(m.sgRNA.unique());genes=m[m.UsedByChronos].drop_duplicates('sgRNA').set_index('sgRNA').Gene;target=genes[genes=='PRMT5 (10419)'].index
head=open('part46488025','rb').readline();n=1019613378
def read(i):
 mid=int(i*n/len(seq));s=max(0,mid-700000);r=requests.get('https://ndownloader.figshare.com/files/46488025',headers={'Range':f'bytes={s}-{mid+700000}'},timeout=100);assert r.status_code==206
 lines=r.content.splitlines()[1:-1];df=pd.read_csv(io.BytesIO(head+b'\n'.join(lines)),index_col=0);return df
import bisect
def sample(t):
 i=seq.index(t)
 for j in range(6):
  df=read(i);print(t[:5],i,df.index[0][:6],df.index[-1][:6],flush=True)
  if t in df.index:df.to_pickle(t[:5]+'.pkl');return
  i+=seq.index(t)-bisect.bisect(seq,df.index[len(df)//2])+1
with cf.ThreadPoolExecutor(4) as pool:list(pool.map(sample,target))
