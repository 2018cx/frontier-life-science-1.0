from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
cols=Path('/app/data/depmap_CRISPRGeneEffect.csv').open().readline().strip().split(',')
targets=['BRAF (673)','KRAS (3845)','MAP2K1 (5604)','MAP2K2 (5605)','MAPK1 (5594)','MAPK3 (5595)','RAF1 (5894)','ARAF (369)','NRAS (4893)','HRAS (3265)','TP53 (7157)']
ix=[0]+[cols.index(g) for g in targets]
x=pd.read_csv('/app/data/depmap_CRISPRGeneEffect.csv',usecols=ix,index_col=False).rename(columns={'Unnamed: 0':'ModelID'})
m=pd.read_csv('/app/data/depmap_Model.csv',usecols=['ModelID','CellLineName','PatientID','OncotreePrimaryDisease'])
v=set(pd.read_csv('/app/analysis/v600e_model_ids.csv').ModelID)
mel=x.merge(m).query("OncotreePrimaryDisease=='Melanoma'").assign(V600E=lambda y:y.ModelID.isin(v))
for g in targets:
 a=mel.loc[mel.V600E,g].dropna();b=mel.loc[~mel.V600E,g].dropna()
 t=mannwhitneyu(a,b,alternative='less',method='asymptotic')
 print(g,len(a),len(b),'medians',a.median(),b.median(),'delta',a.median()-b.median(),'one-sided p',t.pvalue,'U',t.statistic)
p=mel.groupby(['PatientID','V600E'],as_index=False)[targets].median()
print('\nPATIENT TARGETS')
for g in targets:
 a=p.loc[p.V600E,g].dropna();b=p.loc[~p.V600E,g].dropna();t=mannwhitneyu(a,b,alternative='less',method='asymptotic')
 print(g,len(a),len(b),'medians',a.median(),b.median(),'delta',a.median()-b.median(),'one-sided p',t.pvalue,'U',t.statistic)
print('\nBRAF rank by median difference, valid per gene')
# fix dataframe validation for all gene atlas output
q=pd.read_csv('/app/analysis/dependency_whole_matrix_rechecked.csv')
q['complete']=(q.n_pos==45)&(q.n_neg==21)
sub=q[q.complete].sort_values('delta_median')
b=q[q.gene.eq('BRAF (673)')].iloc[0]
print('BRAF p',b.asymptotic_one_sided_p,'BH q',b.BH_q,'delta rank valid all',b.delta_median_rank,'genes tested',len(q))
print('BRAF in completely observed genes median rank',(sub.delta_median<b.delta_median).sum()+1,'of',len(sub),'p-value-rank', (sub.asymptotic_one_sided_p<b.asymptotic_one_sided_p).sum()+1)
print(sub.head(12).to_string(index=False))
print('least median depletion complete',sub.tail(3).to_string(index=False))
