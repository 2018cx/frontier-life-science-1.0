#!/usr/bin/env python3
"""Nifedipine vs DMSO in human embryonic-stem-cell cardiac organoids (5+5)."""
import pandas as pd,numpy as np,json
from scipy import stats
p='/app/analysis/data/GSE270406_NIF_DMSO_RSEM.genes.ExpectedCounts.csv.gz'
d=pd.read_csv(p)
samples=[c for c in d.columns if c not in ['gene_id','gene_symbol','gene_biotype']]
C=d.set_index('gene_id')[samples].astype(float)
meta=pd.DataFrame({'sample':samples,'treatment':['DMSO' if s.startswith('DMSO') else 'Nifedipine' for s in samples]}).set_index('sample')
# median-of-ratios
logc=np.log(C.replace(0,np.nan)); gm=logc.mean(axis=1); keep=gm.notna(); ratios=logc.loc[keep].sub(gm.loc[keep],axis=0); sf=np.exp(ratios.median(axis=0)); sf/=sf.mean()
N=np.log2(C.div(sf,axis=1)+1)
print('samples',meta.to_string()); print('size factors',sf.round(3).to_dict()); print('library counts',C.sum().astype(int).to_dict())
# PCA
v=N.var(axis=1).sort_values(ascending=False).head(1000).index; X=N.loc[v].T; X=X-X.mean(); u,s,vt=np.linalg.svd(X,full_matrices=False); pcs=u*s
print('PCA variance',(s**2/(s**2).sum()).round(4)[:5].tolist())
for i,smp in enumerate(X.index): print('PC',smp,meta.loc[smp,'treatment'],round(pcs[i,0],3),round(pcs[i,1],3))
a=N[meta[meta.treatment=='Nifedipine'].index]; b=N[meta[meta.treatment=='DMSO'].index]
t,pv=stats.ttest_ind(a,b,axis=1,equal_var=False); fc=a.mean(1)-b.mean(1)
r=pd.DataFrame({'gene_symbol':d.set_index('gene_id').gene_symbol,'log2FC':fc,'t':t,'p':pv,'mean_nif':a.mean(1),'mean_dmso':b.mean(1)})
r=pv=r.dropna(subset=['p']); order=np.argsort(r.p.values); q=np.empty(len(r)); q[order]=np.minimum.accumulate((r.p.values[order]*len(r)/np.arange(1,len(r)+1))[::-1])[::-1]; r['q']=np.minimum(q,1)
print('\nDE genes FDR<0.05',int((r.q<.05).sum()),'FDR<0.01',int((r.q<.01).sum()),'nominal p<0.001',int((r.p<1e-3).sum()))
print('top genes'); print(r.sort_values('p').head(30).to_string())
print('\nselected calcium-handling genes')
for g in ['CACNA1C','CACNA1D','CACNA1S','CACNA2D1','CACNB2','RYR2','ATP2A2','PLN','CALM1','CALM2','CAMK2D','CAMK2A','SLC8A1']:
 x=r[r.gene_symbol==g]
 if len(x): print(g,x[['log2FC','p','q','mean_nif','mean_dmso']].to_string(index=False))
r.to_csv('/app/analysis/results/GSE270406_nifedipine_vs_DMSO.tsv',sep='\t')
json.dump({'size_factors':sf.to_dict(),'pca_variance':(s**2/(s**2).sum()).tolist()},open('/app/analysis/results/GSE270406_qc.json','w'),indent=1)
