import pandas as pd,numpy as np
from scipy import stats
m=pd.read_csv('/app/analysis/candi_depmap_bub1_merged.csv'); x=m.loc[m.is_mpm,'BUB1_chronos'].dropna(); y=m.loc[~m.is_mpm,'BUB1_chronos'].dropna()
rows=[]
rows.append(dict(analysis='DepMap21Q4 MPM vs non-MPM',n_mpm=len(x),n_control=len(y),mpm_mean=x.mean(),control_mean=y.mean(),effect=x.mean()-y.mean(),p_param=stats.ttest_ind(x,y,equal_var=False).pvalue,p_nonparam=stats.mannwhitneyu(x,y).pvalue,note='MPM defined by DepMap Subtype=Mesothelioma; 15/16 MPM < -0.5; no normal mesothelial models'))
# KO OLS
r=pd.read_csv('/app/analysis/gse292620_ols_gene_effects.csv'); b=r[r.gene=='BUB1'].iloc[0]
rows.append(dict(analysis='GSE292620 BUB1 KO vs Renilla, cell-line blocked OLS',n_mpm=6,n_control=6,mpm_mean=np.nan,control_mean=np.nan,effect=b.effect_log2CPM,p_param=b.p,p_nonparam=np.nan,note='3 MPM lines x 2 replicates/condition; q_BH='+str(b.q_bh)))
s=pd.read_csv('/app/analysis/gse292620_ols_set_effects.csv')
for _,z in s.iterrows(): rows.append(dict(analysis='GSE292620 '+z['set'],n_mpm=6,n_control=6,mpm_mean=np.nan,control_mean=np.nan,effect=z.effect,p_param=z.p,p_nonparam=np.nan,note='cell-line blocked OLS; n_genes='+str(int(z.n_genes))))
out=pd.DataFrame(rows); out.to_csv('/app/analysis/dependency_summary.csv',index=False); print(out.to_string(index=False))
