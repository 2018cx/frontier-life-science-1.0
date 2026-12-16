from ranges import *
import pandas as pd,numpy as np,bisect
m=pd.read_csv('AvanaGuideMap.csv');keys=sorted(set(m.sgRNA));targets=m[m.UsedByChronos & m.Gene.str.split().str[0].isin('BUB1 MAD2L1 MAD1L1 BUB3 BUB1B TTK PLK1 CDK1 KIF11'.split())].sgRNA.tolist();size=1038109201
def locate(k):
 rank=bisect.bisect_left(keys,k);mid=int(size*rank/len(keys));
 for trial in range(6):
  pos=max(0,mid-160000);data=block((51064568,pos,pos+320000));lines=data.splitlines()[1:-1];row=lines[len(lines)//2];seq=row[:20].decode();idx=bisect.bisect_left(keys,seq);print(k,mid,rank,idx,seq,flush=True)
  if any(line.startswith(k.encode()+b',') for line in lines):return lines
  mid=pos+data.index(row)+round((rank-idx)*size/len(keys))
 raise ValueError(k)
with cf.ThreadPoolExecutor(14) as pool:
 rows=set(sum(pool.map(locate,targets),[]));head=open('AvanaRawReadcounts.csv.tmp','rb').readline();open('panel.csv','wb').write(head+b'\n'.join(sorted(rows)))
