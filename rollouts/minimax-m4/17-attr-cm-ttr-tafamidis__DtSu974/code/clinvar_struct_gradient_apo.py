import pandas as pd,numpy as np
from scipy import stats
allc=pd.read_csv('/app/analysis/tables/clinvar_ttr_protein_variants.tsv',sep='\t').drop_duplicates('protein_change_full');pos=pd.read_csv('/app/analysis/tables/struct_position_metrics_1F41.tsv',sep='\t');x=allc.merge(pos,left_on='mature_pos',right_on='pos',how='left')
def grp(c):
 if c in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']:return 'P/LP'
 if c=='Uncertain significance':return 'VUS'
 if c in ['Benign','Likely benign','Benign/Likely benign']:return 'B/LB'
 return 'other'
x['group']=x.classification.map(grp)
for g,d in x.groupby('group'):print(g,len(d),'resolved',d.rel_sasa.notna().sum(),'median',d.rel_sasa.median(),'buried',(d.rel_sasa<.2).sum())
for a,b in [('P/LP','VUS'),('P/LP','B/LB')]:
 A=x[x.group==a].rel_sasa.dropna();B=x[x.group==b].rel_sasa.dropna();print(a,b,'MW',stats.mannwhitneyu(A,B).pvalue)
x.to_csv('/app/analysis/tables/clinvar_structural_gradient_apo.tsv',sep='\t',index=False)
hc=pd.read_csv('/app/analysis/tables/clinvar_ttr_PLP_criteria.tsv',sep='\t').drop_duplicates('protein_change_full').merge(pos,left_on='mature_pos',right_on='pos')
vus=x[x.group=='VUS'];print('HC P/LP vs VUS',len(hc),hc.rel_sasa.median(),(hc.rel_sasa<.2).sum(),len(vus),vus.rel_sasa.median(),(vus.rel_sasa<.2).sum(),'MW',stats.mannwhitneyu(hc.rel_sasa.dropna(),vus.rel_sasa.dropna()).pvalue)
