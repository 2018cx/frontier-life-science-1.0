import pandas as pd, numpy as np, scipy.stats as st
import statsmodels.formula.api as smf

meta = pd.read_csv('/app/analysis/link1/gse48350_meta.csv')
mat = pd.read_pickle('/app/analysis/link1/gse48350_probe_matrix.pkl')
pmap = pd.read_csv('/app/analysis/link1/gpl570_probe_gene_map.csv').set_index('query')['symbol']
meta = meta.set_index('file').loc[mat.columns].reset_index().rename(columns={'index':'file'})
common = mat.index.intersection(pmap.index)
gene = mat.loc[common].groupby(pmap.loc[common]).mean()

def braak_num(x):
    if isinstance(x,str) and x.startswith('Braak'):
        s=x.replace('Braak stage','').strip()
        if s=='V-VI': return 5.5
        rom={'I':1,'II':2,'III':3,'IV':4,'V':5,'VI':6}
        return rom.get(s)
    return np.nan
meta['braak']=meta['braak_info'].map(braak_num)
meta['mmse']=pd.to_numeric(meta['mmse'],errors='coerce')
meta['age']=pd.to_numeric(meta['age'],errors='coerce')
d=meta.copy()
d['GLS']=gene.loc['GLS'].values
d['GLS2']=gene.loc['GLS2'].values
gls_probes=['203157_s_at','203158_s_at','203159_at','211414_at','221510_s_at','223079_s_at','223080_at','241034_at']
for p in gls_probes: d[p]=mat.loc[p].values

print('=== GLS by disease (all regions) ===')
print(d.groupby('disease')['GLS'].agg(['mean','std','count']).round(3))
mm = smf.ols('GLS ~ C(disease) + age + C(sex) + C(region)', data=d).fit()
print(mm.summary().tables[1])
print('\n=== per-region AD vs normal ===')
rows=[]
for reg,g in d.groupby('region'):
    a=g[g['disease']=='Alzheimers disease']['GLS']; n=g[g['disease']=='normal']['GLS']
    t,p=st.ttest_ind(a,n,equal_var=False)
    rows.append(dict(region=reg, n_AD=len(a), n_norm=len(n), mean_AD=a.mean(), mean_norm=n.mean(),
                     log2fc=a.mean()-n.mean(), p=p))
print(pd.DataFrame(rows).to_string(index=False, float_format=lambda x:f'{x:.4g}'))

ad=d.dropna(subset=['braak'])
print('\n=== within AD: GLS vs Braak (n=%d) ===' % len(ad))
rho,p=st.spearmanr(ad['GLS'],ad['braak']); print(f'pooled Spearman rho={rho:.4f} p={p:.4g}')
for pp in gls_probes:
    r,ppv=st.spearmanr(ad[pp],ad['braak']); print(f'{pp}: rho={r:.4f} p={ppv:.3g}')
r2,p2=st.spearmanr(ad['GLS2'],ad['braak']); print(f'GLS2: rho={r2:.4f} p={p2:.3g}')
fit=smf.ols('GLS ~ braak + age + C(sex) + C(region)', data=ad).fit()
print(fit.summary().tables[1])
print('\n=== GLS vs MMSE (all with score) ===')
dm=d.dropna(subset=['mmse'])
r,p=st.spearmanr(dm['GLS'],dm['mmse']); print(f'Spearman rho={r:.4f} p={p:.3g} n={len(dm)}')
print('\nBraak distribution (AD):', ad['braak'].value_counts().sort_index().to_dict())
d.to_csv('/app/analysis/link1/results/gse48350_sample_gls.csv', index=False)
