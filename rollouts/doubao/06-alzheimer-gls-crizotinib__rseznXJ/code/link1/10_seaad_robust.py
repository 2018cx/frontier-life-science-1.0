import h5py, numpy as np, pandas as pd, scipy.stats as st
import statsmodels.formula.api as smf
expr=pd.read_pickle('/app/analysis/link1/seaad_target_expr.pkl')
obs=pd.read_pickle('/app/analysis/link1/seaad_obs.pkl')
# continuous pseudo-progression score from file (donor-level constant)
f=h5py.File('/app/data/raw/cellxgene/seaad_astro_mtg.h5ad','r')
cpps=f['obs/Continuous Pseudo-progression Score'][:]
df=pd.concat([obs.reset_index(drop=True), expr.reset_index(drop=True)],axis=1)
df['cpps']=cpps
don=df.groupby('donor',observed=True).agg({**{g:'mean' for g in expr.columns},'cpps':'first','braak':'first','sex':'first'}).reset_index()
lab=don[don['braak']!='Reference'].copy()
r,p=st.spearmanr(lab['GLS'],lab['cpps']); print(f'GLS vs continuous pseudo-progression (n={len(lab)} donors): rho={r:+.3f} p={p:.4g}')
for g in ['GFAP','S100B','AQP4','SLC1A3','GJA1','GLUL','ALDH1L1','SLC1A2']:
    r,p=st.spearmanr(lab[g],lab['cpps']); print(f'{g:9s} vs CPPS rho={r:+.3f} p={p:.4g}')

# expression level context: rank panel genes by mean donor expression
print('\nmean donor-pseudobulk expression (labeled donors):')
print(lab[expr.columns].mean().sort_values(ascending=False).round(3).to_string())

# cell-level mixed model via donor-aggregated bootstrap-free approach: OLS with donor means, sex+age only
lab['braak_num']=lab['braak'].map({'Braak 0':0,'Braak II':2,'Braak III':3,'Braak IV':4,'Braak V':5,'Braak VI':6})
fit=smf.ols('GLS ~ braak_num + C(sex)', data=lab).fit()
print('\nparsimonious OLS:', fit.params['braak_num'], fit.pvalues['braak_num'])
# group means per Braak with donor means
print(lab.groupby('braak_num')['GLS'].agg(['mean','std','count']).round(4))

# GLS detection fraction per donor vs stage
fr=df.groupby('donor',observed=True).apply(lambda x: pd.Series({'fGLS':(x['GLS']>0).mean(),'braak':x['braak'].iloc[0]}), include_groups=False)
fr=fr[fr['braak']!='Reference']; fr['bn']=fr['braak'].map({'Braak 0':0,'Braak II':2,'Braak III':3,'Braak IV':4,'Braak V':5,'Braak VI':6})
r,p=st.spearmanr(fr['fGLS'],fr['bn']); print(f'\ndonor GLS detection fraction vs Braak rho={r:+.3f} p={p:.4g}')
print(fr.groupby('bn')['fGLS'].agg(['mean','std','count']).round(3))
