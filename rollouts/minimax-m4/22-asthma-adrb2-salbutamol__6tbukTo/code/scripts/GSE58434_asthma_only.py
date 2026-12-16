#!/usr/bin/env python3
import sys,json
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
path,meta_path,out=sys.argv[1:4]
d=pd.read_csv(path,sep='\t');m=pd.DataFrame(json.load(open(meta_path)))
for key in ['disease','treatment','donor']:
 m[key]=m.characteristics.apply(lambda x: next((v.split(': ',1)[1] for v in x if v.startswith(key+': ')),None))
m=m[m.title.isin(d.columns)].copy();m=m[m.disease.eq('Asthma')]
e=d[m.title].copy();e.index=d.gene_short_name;e=e.groupby(level=0).sum();l=np.log2(e+0.1)
pairs=[]
for donor,g in m.groupby('donor'):
 b=g[g.treatment.eq('Baseline')].title.tolist();a=g[g.treatment.eq('Albuterol')].title.tolist()
 if len(a)==len(b)==1:pairs.append((donor,b[0],a[0]))
delta=l[[p[2] for p in pairs]].to_numpy()-l[[p[1] for p in pairs]].to_numpy()
with np.errstate(all='ignore'):t,p=stats.ttest_1samp(delta,0,axis=1)
r=pd.DataFrame({'gene':l.index,'mean_log2FC':delta.mean(axis=1),'t':t,'p':p,'mean_FPKM':e.mean(axis=1).to_numpy()})
r['q_BH']=multipletests(r.p.fillna(1),method='fdr_bh')[1];r=r.sort_values('p');r.to_csv(out,index=False)
print('paired asthma donors',len(pairs),[p[0] for p in pairs])
for q in [.05,.01]:
 x=r[(r.mean_FPKM>=1)&(r.q_BH<q)];print('q',q,'n',len(x),'up',(x.mean_log2FC>0).sum(),'down',(x.mean_log2FC<0).sum())
print(r[r.mean_FPKM>=1].head(30).to_string(index=False))
print('\nADRB genes')
print(r[r.gene.isin(['ADRB1','ADRB2','ADRB3'])].to_string(index=False))
