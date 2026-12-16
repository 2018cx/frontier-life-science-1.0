import sys,pandas as pd,numpy as np
sys.path.insert(0,'/app/analysis/scripts')
from geo_matrix import read_series_matrix
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
m,s,e=read_series_matrix('/app/data/raw/geo/GSE37058_series_matrix.txt.gz')
s=s.set_index('geo_accession')
y=np.log2(e.loc['4843_at',s.index].astype(float))
d=s.copy();d['y']=y;d=d[d.char_included_in_analysis=='Yes']
print(d.groupby(['char_pathway','char_batch']).size())
print(d.groupby('char_pathway')['y'].agg(['count','mean','std']))
fit=smf.ols("y ~ C(char_pathway, Treatment(reference='GFP')) + C(char_batch)",data=d).fit(cov_type='HC3')
print(fit.summary().tables[1])
# genomewide vectorized OLS for NOS2 vs GFP, batch adjusted
sel=d[d.char_pathway.isin(['NOS2','GFP'])]
X=pd.DataFrame({'Intercept':1.0,'NOS2':(sel.char_pathway=='NOS2').astype(float).values,
               'batch2':(sel.char_batch=='2').astype(float).values,'batch4':(sel.char_batch=='4').astype(float).values},index=sel.index)
Y=np.log2(e.loc[:,sel.index].astype(float).T)
Xv=X.to_numpy();Yv=Y.to_numpy()
XtX_inv=np.linalg.inv(Xv.T@Xv);Bv=XtX_inv@Xv.T@Yv
res=Yv-Xv@Bv;df=len(sel)-Xv.shape[1];s2=(res**2).sum(0)/df
se=np.sqrt(np.outer(np.diag(XtX_inv),s2))
tv=Bv/se
from scipy.stats import t as tdist
pv=2*tdist.sf(abs(tv),df)
qv=multipletests(pv.flatten(),method='fdr_bh')[1].reshape(pv.shape)
ci=list(X.columns).index('NOS2')
out=pd.DataFrame({'log2FC':Bv[ci],'t':tv[ci],'p':pv[ci],'q':qv[ci]},index=Y.columns)
print('DE q<.05',(out.q<.05).sum(),'q<.05 absfc>1',((out.q<.05)&(out.log2FC.abs()>1)).sum())
print(out.loc[['4842_at','4843_at','4846_at']].to_string())
print(out.sort_values('p').head(30).to_string())
out.to_csv('/app/analysis/results/GSE37058_NOS2_vs_GFP_ols.csv')
