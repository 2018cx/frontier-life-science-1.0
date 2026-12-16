import pandas as pd,numpy as np
from scipy import stats
allc=pd.read_csv('/app/analysis/tables/clinvar_ttr_protein_variants.tsv',sep='\t').drop_duplicates('protein_change_full')
g=pd.read_csv('/app/analysis/tables/gnomad_ttr_gnomad_r4_protein_variants.tsv',sep='\t');g=g[(g.consequence=='missense_variant')&g.protein_change.notna()&(g.mature_pos>=1)&(g.mature_pos<=127)].copy();g['af_max']=g[['exome_af','genome_af']].max(axis=1);g=g.sort_values('af_max',ascending=False).drop_duplicates('protein_change')
allc['in_gnomad']=allc.protein_change_full.isin(set(g.protein_change));allc['af_max']=allc.protein_change_full.map(g.set_index('protein_change').af_max)
def grp(c):
 if c in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']:return 'P/LP'
 if c=='Uncertain significance':return 'VUS'
 if c in ['Benign','Likely benign','Benign/Likely benign']:return 'B/LB'
 return 'other'
allc['group']=allc.classification.map(grp)
hc=pd.read_csv('/app/analysis/tables/clinvar_ttr_PLP_criteria.tsv',sep='\t').drop_duplicates('protein_change_full');hc['in_gnomad']=hc.protein_change_full.isin(set(g.protein_change))
for grp,df in allc.groupby('group'):
 print(grp,len(df),'in gnomAD',df.in_gnomad.sum(),'median AF',df.af_max.median(),'AF>1e-4',(df.af_max>1e-4).sum())
print('high-confidence P/LP',len(hc),'in gnomAD',hc.in_gnomad.sum())
vus=allc[allc.group=='VUS'];tab=[[hc.in_gnomad.sum(),len(hc)-hc.in_gnomad.sum()],[vus.in_gnomad.sum(),len(vus)-vus.in_gnomad.sum()]];print('HC P/LP vs VUS table',tab,'Fisher',stats.fisher_exact(tab))
allc.to_csv('/app/analysis/tables/clinvar_gnomad_presence.tsv',sep='\t',index=False)
