import os
import numpy as np,pandas as pd
from scipy import stats
OUT='/app/analysis/tables'
c=pd.read_csv('/app/data/raw/GSE138852_counts.csv.gz',index_col=0)
v=pd.read_csv('/app/data/raw/GSE138852_covariates.csv.gz',index_col=0)
v.index=v.index.astype(str); c.columns=c.columns.astype(str)
v=v.loc[c.columns]
v['library']=v.index.str.extract(r'_([A-Za-z0-9]+_[A-Za-z0-9]+)$')[0]
# fallback: barcode suffix identifies pooled library
v['library']=v.index.str.split('_').str[-2]+'_'+v.index.str.split('_').str[-1]
v['group']=v['oupSample.batchCond'].map({'AD':'AD','ct':'Control'})
print('libraries',v.library.nunique(),v.groupby(['group','library']).size().to_string())
G=['MAPT','MAP2','RBFOX3','SNAP25','SYT1','STMN2','NEFL','SLC17A7','GAD1','PDE5A','PRKG1','GFAP','AIF1','C3','APOE']
rows=[]
for (lib,ct),ix in v.groupby(['library','oupSample.cellType']).groups.items():
 s=c.loc[:,ix].sum(axis=1); tot=s.sum()
 for g in G:
  if g in c.index: rows.append({'library':lib,'group':v.loc[ix,'group'].iloc[0],'celltype':ct,'gene':g,'count':int(s[g]),'total_umi':int(tot),'n_cells':len(ix)})
r=pd.DataFrame(rows); r['cpm']=r['count']/r['total_umi']*1e6; r['log2cpm']=np.log2(r['cpm']+1)
r.to_csv(f'{OUT}/GSE138852_celltype_pseudobulk.tsv',sep='\t',index=False)
out=[]
for ct in sorted(r.celltype.unique()):
 for g in G:
  x=r[(r.celltype==ct)&(r.gene==g)]
  a=x[x.group=='AD'].log2cpm; b=x[x.group=='Control'].log2cpm
  if len(a)<2 or len(b)<2: continue
  t,p=stats.ttest_ind(a,b,equal_var=False); u,pu=stats.mannwhitneyu(a,b)
  out.append({'celltype':ct,'gene':g,'n_AD':len(a),'n_Control':len(b),'mean_AD':a.mean(),'mean_Control':b.mean(),'diff':a.mean()-b.mean(),'welch_p':p,'mannwhitney_p':pu})
o=pd.DataFrame(out); o.to_csv(f'{OUT}/GSE138852_tests.tsv',sep='\t',index=False)
print(o[o.gene.isin(['MAPT','RBFOX3','SNAP25','PDE5A','GFAP','C3','APOE'])].to_string(index=False))
print('\nMAPT values'); print(r[r.gene=='MAPT'][['library','group','celltype','n_cells','cpm','log2cpm']].to_string(index=False))
