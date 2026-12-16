import pandas as pd,numpy as np
from scipy import stats
allc=pd.read_csv('/app/analysis/tables/clinvar_ttr_protein_variants.tsv',sep='\t').drop_duplicates('protein_change_full')
pos=pd.read_csv('/app/analysis/tables/struct_position_metrics_3TCT.tsv',sep='\t')
x=allc.merge(pos,left_on='mature_pos',right_on='pos',how='left')
def grp(c):
 if c in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']: return 'P/LP'
 if c in ['Benign','Likely benign','Benign/Likely benign']: return 'B/LB'
 if c=='Uncertain significance': return 'VUS'
 return 'other'
x['group']=x.classification.map(grp)
for g,df in x.groupby('group'):
 print(g,'n',len(df),'with structure',df.rel_sasa.notna().sum(),'median rel_sasa',df.rel_sasa.median(),'buried', (df.rel_sasa<0.2).sum(), 'near ligand',(df.dist_ligand<5).sum())
for a,b in [('P/LP','VUS'),('P/LP','B/LB'),('VUS','B/LB')]:
 A=x[x.group==a].rel_sasa.dropna();B=x[x.group==b].rel_sasa.dropna();print(a,b,'MW',stats.mannwhitneyu(A,B).pvalue)
x.to_csv('/app/analysis/tables/clinvar_structural_gradient.tsv',sep='\t',index=False)
