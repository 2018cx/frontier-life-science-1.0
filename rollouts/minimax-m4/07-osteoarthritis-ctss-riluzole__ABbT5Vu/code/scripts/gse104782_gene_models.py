import anndata as ad,pandas as pd,numpy as np,statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
x=ad.read_h5ad('/app/analysis/results/GSE104782_tpm.h5ad'); x=x[x.obs.n_genes>=1000].copy()
x.layers['log']=x.X.copy(); x.layers['log'].data=np.log1p(x.layers['log'].data)
genes=['MMP13','ADAMTS5','ADAMTS4','MMP1','MMP3','IL1B','CXCL8','CCL2','PTGS2','NOS2','TNFAIP6','LIF','OSM','CXCL1','CXCL2','COL2A1','ACAN','COMP','COL9A1','COL11A1','SOX9','PRG4','FMOD','PRELP']
for g in genes+['CTSS']:
 x.obs[g]=np.asarray(x[:,g].layers['log'].toarray()).ravel()
pb=x.obs.groupby(['donor','stage'],observed=True)[genes+['CTSS']].mean().reset_index()
rows=[]
for g in genes:
 fit=smf.ols(f'{g} ~ CTSS + stage + C(donor)',data=pb).fit(cov_type='HC3')
 rows.append({'gene':g,'CTSS_coef':fit.params['CTSS'],'se':fit.bse['CTSS'],'p':fit.pvalues['CTSS']})
r=pd.DataFrame(rows); r['fdr_bh']=multipletests(r.p,method='fdr_bh')[1]
print(r.sort_values('p').to_string(index=False))
r.to_csv('/app/analysis/results/GSE104782_ctss_gene_models.tsv',sep='\t',index=False)
