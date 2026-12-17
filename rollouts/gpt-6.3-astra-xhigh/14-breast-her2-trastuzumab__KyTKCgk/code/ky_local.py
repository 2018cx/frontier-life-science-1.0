from targeted import *
name='KYRawReadcounts.csv';gm=pd.read_csv(R/'KYGuideMap.csv');v=gm[gm.UsedByChronos&(gm.nAlignments==1)].set_index('sgRNA');v['sym']=v.Gene.str.split().str[0];gs=gm.groupby('sgRNA').Gene.first().dropna().str.split().str[0].sort_values().reset_index();ranks=gs.groupby('Gene').apply(lambda q:np.mean(q.index),include_groups=False).to_dict();sym=v.sym.to_dict();pos=pd.to_numeric(v.GenomeAlignment.str.extract('^chr17_(\\d+)_',expand=False));g=v[(pos-39712000).abs()<=250000]

def find(k):
 want=set(g[g.sym==k].index);center=(ranks[k]+1500)*5310;span=120000;seen=[]
 for i in range(9):
  left=int(max(0,min(center-span,size(name)-2*span)));a=block(name,left,left+span*2);lines=a.split(b'\n')[1:-1];seqs={l.split(b',')[0].decode():l for l in lines};offsets=[(ranks[k]-ranks[sym[t]]) for t in seqs if t in sym];center=left+span
  if want.issubset(seqs):print(k,'found',i+1,center,flush=True);return [seqs[u] for u in sorted(want)]
  if not offsets:break
  diff=np.median(offsets);seen.append((center,int(diff)))
  if i>=2 and abs(diff)<120:span=700000
  new=center+np.clip(diff,-5000,5000)*5330
  if abs(diff)>3500 and i>=2:break
  center=new
 print(k,'not found',seen,flush=True);return []
with ThreadPoolExecutor(4) as exe:
 tasks=sorted(set(g.sym)-set(['ERBB2','CDK12','GRB7','GSDMB','IKZF3']))
 with open('out/ky_extra.tsv','wb') as f:
  for rows in exe.map(find,tasks):
   for l in rows:f.write(l+b'\n')
