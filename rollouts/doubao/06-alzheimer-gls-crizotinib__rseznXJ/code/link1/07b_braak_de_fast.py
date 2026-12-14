import pandas as pd, numpy as np, json
from scipy import stats
from statsmodels.stats.multitest import multipletests

md = pd.read_csv('/app/analysis/link1/metadata_clean.csv')
gene = pd.read_pickle('/app/analysis/link1/gene_matrix.pkl')
md = md.set_index('file').loc[gene.columns].reset_index().rename(columns={'index':'file'})
g = gene.T; g.index = md['file']
d = md[['file','braak','region','age','sex','pmi','ph']].merge(g, left_on='file', right_index=True)
sub = d[d['braak'].isin([0,1,5,6])].copy()
sub['grp']=(sub['braak']>=5).astype(int)
print('high:',(sub.grp==1).sum(),'low:',(sub.grp==0).sum())
genes=[c for c in sub.columns if c not in ['file','braak','region','age','sex','pmi','ph','grp']]
X = pd.get_dummies(sub[['grp','region','age','sex','pmi','ph']], columns=['region','sex'], drop_first=True, dtype=float)
X.insert(0,'intercept',1.0)
Xv=X.values.astype(float)
Y=sub[genes].values.astype(float)
# OLS vectorized
XtX_inv=np.linalg.inv(Xv.T@Xv)
beta=XtX_inv@Xv.T@Y
res=Y-Xv@beta
n,k=Xv.shape
sigma2=(res**2).sum(axis=0)/(n-k)
se=np.sqrt(np.outer(np.diag(XtX_inv),sigma2))
tstat=beta/se
pval=2*stats.t.sf(np.abs(tstat),df=n-k)
grp_i=list(X.columns).index('grp')
de=pd.DataFrame({'gene':genes,'log2fc_hiVlo':beta[grp_i],'p':pval[grp_i]})
de['fdr']=multipletests(de['p'],method='fdr_bh')[1]
de=de.set_index('gene').sort_values('log2fc_hiVlo',ascending=False)
de.to_csv('/app/analysis/link1/results/braak_hiVlo_DE.csv')
print('up FDR<.05:',((de.fdr<.05)&(de.log2fc_hiVlo>0)).sum(),' down:',((de.fdr<.05)&(de.log2fc_hiVlo<0)).sum())
print(de.head(15).round(3).to_string())
print('...'); print(de.tail(10).round(3).to_string())
print('\nKey genes:'); print(de.loc[['GLS','GLS2','GFAP','S100B','AQP4','SLC1A2','GLUL','SNAP25','SLC17A7','APOE','C3','VIM']].round(4))
json.dump({'up':de.head(150).index.tolist(),'down':de.sort_values('log2fc_hiVlo').head(150).index.tolist()},
          open('/app/analysis/link1/results/ad_braak_signature.json','w'))
print('saved')
