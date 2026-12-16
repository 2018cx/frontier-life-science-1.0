from scipy import stats
import itertools,numpy as np,pandas as pd
x=pd.read_csv('/app/analysis/tables/PXD027747_mouse_TTR_evidence.tsv',sep='\t')
s=x[(x['Seeded or un-seeded']=='Seeded')&x.ttr_peptide_hypotheses.notna()].ttr_peptide_hypotheses.astype(float).tolist();u=x[(x['Seeded or un-seeded']=='Un-seeded')&x.ttr_peptide_hypotheses.notna()& (x['Amyloid fibril protein'].isna())].ttr_peptide_hypotheses.astype(float).tolist()
print('seeded',s,'unseeded',u)
print('MW',stats.mannwhitneyu(s,u,alternative='two-sided'))
vals=s+u;n=len(s);obs=np.mean(s)-np.mean(u);cnt=tot=0
for idx in itertools.combinations(range(len(vals)),n):
 a=[vals[i] for i in idx];b=[vals[i] for i in range(len(vals)) if i not in idx]
 if abs(np.mean(a)-np.mean(b))>=abs(obs)-1e-12:cnt+=1
 tot+=1
print('mean diff',obs,'exact two-sided permutation p',cnt/tot,'n permutations',tot)
