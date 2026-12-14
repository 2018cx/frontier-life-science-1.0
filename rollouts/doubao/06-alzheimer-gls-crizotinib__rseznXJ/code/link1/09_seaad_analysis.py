import pandas as pd, numpy as np, scipy.stats as st
import statsmodels.formula.api as smf

expr=pd.read_pickle('/app/analysis/link1/seaad_target_expr.pkl')
obs=pd.read_pickle('/app/analysis/link1/seaad_obs.pkl')
assert len(expr)==len(obs)
genes=expr.columns.tolist()
df=pd.concat([obs.reset_index(drop=True), expr.reset_index(drop=True)], axis=1)

# donor pseudobulk: mean log-norm expression and detection fraction
agg={g:('mean') for g in genes}
pb=df.groupby('donor', observed=True).agg({**{g:'mean' for g in genes},
                                           'braak':'first','cerad':'first','disease':'first',
                                           'cog':'first','adnc':'first','sex':'first','age':'first',
                                           'pmi':'first','apoe4':'first'}).reset_index()
frac=df.groupby('donor', observed=True)[genes].apply(lambda x:(x>0).mean()).reset_index()
frac=frac.add_prefix('frac_').rename(columns={'frac_donor':'donor'})
pb=pb.merge(frac,on='donor')
ncell=df.groupby('donor',observed=True).size().rename('n_cells').reset_index()
pb=pb.merge(ncell,on='donor')
braak_num={'Braak 0':0,'Braak II':2,'Braak III':3,'Braak IV':4,'Braak V':5,'Braak VI':6}
pb['braak_num']=pb['braak'].map(braak_num)
print('donors:', len(pb)); print(pb['braak'].value_counts())
print('cells per donor median:', pb.n_cells.median())

lab=pb.dropna(subset=['braak_num']).copy()
print('\n=== donor-level Spearman: GLS (mean expr in astrocytes) vs Braak ===')
for g in ['GLS','GLS2','GFAP','VIM','AQP4','S100B','CD44','C3','SERPINA3','LCN2','ALDH1L1','SLC1A2','SLC1A3','GLUL','GJA1']:
    r,p=st.spearmanr(lab[g], lab['braak_num'])
    print(f'{g:10s} rho={r:+.3f} p={p:.4g}')
r,p=st.spearmanr(lab['frac_GLS'], lab['braak_num'])
print(f'GLS detection fraction vs Braak: rho={r:+.3f} p={p:.4g}')

# adjusted OLS (pseudobulk); encode age/pmi ordinal categories as strings
fit=smf.ols('GLS ~ braak_num + C(sex) + C(age) + C(pmi)', data=lab).fit()
print('\nOLS GLS ~ Braak + sex + age + PMI (donor pseudobulk, n=%d)'%len(lab))
print(fit.summary().tables[1])
fit2=smf.ols('frac_GLS ~ braak_num + C(sex) + C(age) + C(pmi)', data=lab).fit()
print('GLS fraction model braak coef=%.4f p=%.4g'%(fit2.params['braak_num'], fit2.pvalues['braak_num']))

# including Reference group coded as -1 (neurotypical younger refs)
allp=pb.copy(); allp['stage']=allp['braak_num'].fillna(-1)
r,p=st.spearmanr(allp['GLS'], allp['stage']); print(f'\nwith Reference coded -1: GLS rho={r:+.3f} p={p:.4g} (n={len(allp)})')

print('\n=== GLS co-expression in astrocyte pseudobulk (donor-level Spearman) ===')
rows=[]
for g in genes:
    if g in ('GLS',): continue
    r,p=st.spearmanr(lab['GLS'],lab[g]); rows.append((g,r,p))
co=pd.DataFrame(rows,columns=['gene','rho','p']).sort_values('rho',ascending=False)
co['fdr']=__import__('statsmodels').stats.multitest.multipletests(co['p'],method='fdr_bh')[1]
print(co.to_string(index=False,float_format=lambda x:f'{x:.3g}'))
co.to_csv('/app/analysis/link1/results/seaad_gls_coexpression_astrocytes.csv',index=False)

# GLS vs CERAD and cognition
lab['cerad_ord']=lab['cerad'].map({'Absent':0,'Sparse':1,'Moderate':2,'Frequent':3})
r,p=st.spearmanr(lab['GLS'],lab['cerad_ord']); print(f'\nGLS vs CERAD: rho={r:+.3f} p={p:.4g}')
lab['dementia']=(lab['cog']=='Dementia').astype(int)
print('GLS mean dementia vs no dementia:')
print(lab.groupby('dementia')['GLS'].agg(['mean','std','count']).round(4))
t,pt=st.ttest_ind(lab[lab.dementia==1]['GLS'],lab[lab.dementia==0]['GLS'],equal_var=False)
print('Welch t p=%.4g'%pt)

# per-supertype GLS across Braak (cell-level descriptive, donor mixed view)
cell=df.copy(); cell['braak_num']=cell['braak'].map(braak_num)
cell=cell.dropna(subset=['braak_num'])
print('\nGLS mean by Braak (cell-level, astrocytes):')
print(cell.groupby('braak_num')['GLS'].agg(['mean','median','count']).round(4))
print('\nGLS by supertype (mean):', cell.groupby('supertype',observed=True)['GLS'].mean().round(3).to_dict())
pb.to_csv('/app/analysis/link1/results/seaad_donor_pseudobulk.csv',index=False)
lab.to_csv('/app/analysis/link1/results/seaad_donor_labeled.csv',index=False)
