import pandas as pd, numpy as np, scipy.stats as st
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

md = pd.read_csv('/app/analysis/link1/metadata_clean.csv')
mat = pd.read_pickle('/app/analysis/link1/expr_probe_matrix.pkl')
pmap = pd.read_csv('/app/analysis/link1/probe_gene_map.csv').set_index('query')['symbol']
md = md.set_index('file').loc[mat.columns].reset_index().rename(columns={'index':'file'})
assert (md['file'].values == mat.columns.values).all()

# gene-level collapse (mean of mapped probes); keep all probes for GLS
common = mat.index.intersection(pmap.index)
gene_mat = mat.loc[common].groupby(pmap.loc[common]).mean()
print('genes:', gene_mat.shape[0], 'samples:', gene_mat.shape[1])

gls_probes = ['203157_s_at','203158_s_at','203159_at','211414_at','221510_s_at']
d = md.copy()
d['GLS'] = gene_mat.loc['GLS'].values
d['GLS2'] = gene_mat.loc['GLS2'].values
for p in gls_probes:
    d[p] = mat.loc[p].values

# ---------- 1. per-region Spearman GLS vs Braak ----------
rows=[]
for reg, g in d.groupby('region'):
    rho, p = st.spearmanr(g['GLS'], g['braak'])
    m = smf.ols('GLS ~ braak + age + C(sex) + pmi + ph', data=g).fit()
    rows.append(dict(region=reg, n=len(g), spearman_rho=rho, spearman_p=p,
                     ols_beta_braak=m.params['braak'], ols_p_braak=m.pvalues['braak'],
                     ols_r2=m.rsquared))
regres = pd.DataFrame(rows).sort_values('spearman_rho', ascending=False)
regres.to_csv('/app/analysis/link1/results/region_gls_braak.csv', index=False)
print('\n=== GLS vs Braak by region (Spearman + adjusted OLS) ===')
print(regres.to_string(index=False, float_format=lambda x: f'{x:.4g}'))

# ---------- 2. pooled mixed model (subject random intercept, region fixed) ----------
mm = smf.mixedlm('GLS ~ braak + age + C(sex) + pmi + ph + C(region)', data=d, groups=d['subject'])
mf = mm.fit(reml=True, method='lbfgs')
print('\n=== Pooled mixed LM: GLS ~ Braak + covariates + region FE, subject RE ===')
print(mf.summary().tables[1].loc[['braak','age','pmi','ph']])
rho_pool, p_pool = st.spearmanr(d['GLS'], d['braak'])
print(f'pooled Spearman rho={rho_pool:.4f} p={p_pool:.3e}  n={len(d)}')

# probe-level pooled check
print('\n=== GLS probe-level pooled Spearman vs Braak ===')
for p in gls_probes:
    r,pp = st.spearmanr(d[p], d['braak'])
    print(f'{p}: rho={r:.4f} p={pp:.2e}')
r,pp = st.spearmanr(d['GLS2'], d['braak']); print(f'GLS2: rho={r:.4f} p={pp:.2e}')

# ---------- 3. neuropath category & CDR & plaque ----------
print('\n=== GLS mean by neuropathological category (pooled) ===')
print(d.groupby('neurocat')['GLS'].agg(['mean','std','count']).round(3))
kw = st.kruskal(*[g['GLS'].values for _,g in d.groupby('neurocat')])
print('Kruskal-Wallis H=%.3f p=%.3e' % kw)
mc = smf.ols('GLS ~ C(neurocat) + age + C(sex) + pmi + ph + C(region)', data=d).fit()
print(mc.summary().tables[1])
for var in ['cdr','plaque']:
    r,pp = st.spearmanr(d['GLS'], d[var])
    print(f'GLS vs {var}: Spearman rho={r:.4f} p={pp:.2e}')

d.to_csv('/app/analysis/link1/results/sample_gls_values.csv', index=False)
gene_mat.to_pickle('/app/analysis/link1/gene_matrix.pkl')
