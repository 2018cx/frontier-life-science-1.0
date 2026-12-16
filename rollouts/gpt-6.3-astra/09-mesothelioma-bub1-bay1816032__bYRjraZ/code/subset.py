from ranges import *
import pandas as pd,numpy as np,bisect
m=pd.read_csv('AvanaGuideMap.csv');keys=sorted(set(m.sgRNA));targets=m.query('Gene=="BUB1 (699)"').sgRNA.tolist();size=1038109201
def locate(k):
 rank=bisect.bisect_left(keys,k);mid=int(size*rank/len(keys));
 for trial in range(6):
  pos=max(0,mid-160000);data=block((51064568,pos,pos+320000));lines=data.splitlines()[1:-1];row=lines[len(lines)//2];seq=row[:20].decode();idx=bisect.bisect_left(keys,seq);print(k,mid,rank,idx,seq,flush=True)
  if any(line.startswith(k.encode()+b',') for line in lines):return lines
  mid=pos+data.index(row)+round((rank-idx)*size/len(keys))
 raise ValueError(k)
with cf.ThreadPoolExecutor(5) as pool:
 rows=set(sum(pool.map(locate,targets),[]));head=open('AvanaRawReadcounts.csv.tmp','rb').readline();open('subset.csv','wb').write(head+b'\n'.join(sorted(rows)))
