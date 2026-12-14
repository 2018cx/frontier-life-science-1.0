import pandas as pd, numpy as np, scipy.stats as st
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

md = pd.read_csv('/app/analysis/link1/metadata_clean.csv')
gene = pd.read_pickle('/app/analysis/link1/gene_matrix.pkl')
md = md.set_index('file').loc[gene.columns].reset_index().rename(columns={'index':'file'})
g = gene.T
g.index = md['file']
d = md[['file','braak','region','age','sex','pmi','ph']].merge(g, left_on='file', right_index=True)

# pooled cohort: Braak 0-1 (low) vs 5-6 (high), region FE + covariates
hi = d[d['braak'].isin([5,6])]; lo = d[d['braak'].isin([0,1])]
sub = pd.concat([hi,lo]); sub['grp']=(sub['braak']>=5).astype(int)
print('high n=',len(hi),' low n=',len(lo))
genes=[c for c in sub.columns if c not in ['file','braak','region','age','sex','pmi','ph','grp']]
res=[]
for gn in genes:
    fit=smf.ols(f'Q("{gn}") ~ grp + C(region) + age + C(sex) + pmi + ph', data=sub).fit()
    res.append((gn, fit.params['grp'], fit.pvalues['grp']))
de=pd.DataFrame(res, columns=['gene','log2fc_hiVlo','p']).set_index('gene')
de['fdr']=multipletests(de['p'],method='fdr_bh')[1]
de=de.sort_values('log2fc_hiVlo', ascending=False)
de.to_csv('/app/analysis/link1/results/braak_hiVlo_DE.csv')
print('up FDR<0.05:', ((de.fdr<0.05)&(de.log2fc_hiVlo>0)).sum(), ' down:', ((de.fdr<0.05)&(de.log2fc_hiVlo<0)).sum())
print('\nTop 20 UP with Braak:'); print(de.head(20).round(3).to_string())
print('\nGLS row:'); print(de.loc[['GLS','GLS2','GFAP','SLC1A2','SNAP25']].round(4))
# save ranked lists (top 150 by effect size among FDR<0.05, fallback rank)
up=de[de.log2fc_hiVlo>0].head(150).index.tolist()
dn=de.sort_values('log2fc_hiVlo').head(150).index.tolist()
import json
json.dump({'up':up,'down':dn}, open('/app/analysis/link1/results/ad_braak_signature.json','w'))
print('\nsaved top150 up/down')
