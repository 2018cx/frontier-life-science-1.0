import pandas as pd,numpy as np,sys,gzip
sys.path.insert(0,'/app/analysis/scripts');from load_microarrays import read_matrix
from scipy import stats
out=[]
with gzip.open('/app/data/GPL10558.annot.gz','rt') as f:
 for l in f:
  if l.startswith('ID\t'):a=pd.read_csv(f,sep='\t',names=l.rstrip().split('\t'),dtype=str,on_bad_lines='skip');break
probes=a.loc[a['Gene symbol'].fillna('').apply(lambda s:'GLS' in {x.strip() for x in s.replace('///',';').split(';')}),'ID']
print('GLS probes',probes.tolist())
sars=[]
for series in ['GSE59340','GSE59342']:
 x,m=read_matrix(f'/app/data/{series}/{series}_series_matrix.txt.gz');x=np.log2(x.clip(.1))
 m['treat']=m.title.str.extract(r'_(Crizotinib|Ciclopirox|CONTROL)_').iloc[:,0].fillna('CONTROL')
 m['time']=m.title.str.extract(r'(8h|24h)').iloc[:,0].fillna('8h')
 print(series,m[['title','treat','time']].to_string(index=False))
 for probe in probes:
  for tim in ['8h','24h']:
   k=m.time.eq(tim);tr=m.treat.eq('Crizotinib')&k;ct=m.treat.eq('CONTROL')&k
   y=x.loc[probe].to_numpy();res=stats.ttest_ind(y[tr.to_numpy()],y[ct.to_numpy()],equal_var=False)
   rec=dict(series=series,probe=probe,time=tim,effect=y[tr.to_numpy()].mean()-y[ct.to_numpy()].mean(),n_treatment=tr.sum(),n_control=ct.sum(),p=res.pvalue)
   out.append(rec);print(rec,flush=True)
  # signature all shared expressed probes for disease reversal (two controls are common common pooled timepoint)
  active=x.mean(axis=1)>np.log2(30)
  ctrl=x.loc[:,m.treat.eq('CONTROL')].mean(axis=1);fc=x.sub(ctrl,axis=0)
  sig=fc.loc[:,m.treat.eq('Crizotinib')].mean(axis=1);sig.to_csv(f'/app/analysis/outputs/{series}_crizotinib_logFC.csv',header=['logFC'])
  pd.DataFrame({'logFC8h':fc.loc[:,m.title.str.contains('Crizotinib_8h')].mean(axis=1),'logFC24h':fc.loc[:,m.title.str.contains('Crizotinib_24h')].mean(axis=1)}).to_csv(f'/app/analysis/outputs/{series}_crizotinib_times_logFC.csv')
  sr=pd.DataFrame(fc.loc[:,m.treat.ne('CONTROL') & m.time.eq('8h')].mean(axis=1));sr.columns=['logFC'];sars.append((series,sr))
pd.DataFrame(out).to_csv('/app/analysis/outputs/microarray_crizotinib_GLS.tsv',sep='\t',index=False)
for (s1,a),(s2,b) in __import__('itertools').combinations(sars,2):
 common=a.index.intersection(b.index);print('replication',s1,s2,len(common),stats.pearsonr(a.loc[common].logFC,b.loc[common].logFC),flush=True)
