import anndata as ad, numpy as np, pandas as pd
from bulk import vector,tab,raw
for c in ['Astrocyte','L4-IT','Immune']:
 a=ad.read_h5ad(raw/(c+'.h5ad')); ff=np.flatnonzero(a.obs['Brain Region'].eq('MTG')); o=a.obs.iloc[ff].copy(); dd=pd.read_csv(tab/(c+'_donor_region.tsv'),sep='\t').query('region=="MTG"').set_index('donor'); x=pd.DataFrame(a.X[ff],columns=a.var_names,index=o['Donor ID']).groupby(level=0).sum().reindex(dd.index); assert x.index.equals(dd.index)
 for v in ['braak','adnc']:
  keep=(x.ge(10).sum()>len(x)/2); xx=x.loc[:,keep]; d=np.log2((xx+.5).div(x.sum(1)+1,axis=0)*1e6); s=vector(dd,d,v+' + age + C(sex) + pmi + rin',v).replace([np.inf,-np.inf],np.nan).dropna();print(c,v,len(dd),len(s),'GLS t',s.GLS); s.rename('t').to_csv(tab/(f'seaSig_{c}_{v}.tsv'),sep='\t')
