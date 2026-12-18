import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
m=pd.read_csv('analysis/data/DepMap23Q2_Model.csv').set_index('ModelID')
f=pd.read_csv('analysis/data/DepMap23Q2_OmicsFusionFiltered.csv')
pos=f.loc[f.FusionName.eq('BCR--ABL1'),['ModelID','JunctionReadCount']].drop_duplicates()
targets={'ABL1':'ABL1 (25)','BCR':'BCR (613)','ABL2':'ABL2 (27)','FYN':'FYN (2534)','SRC':'SRC (6714)','PCNA':'PCNA (5111)','MKI67':'MKI67 (4288)'}
e=pd.read_csv('analysis/data/DepMap23Q2_CRISPRGeneEffect.csv',usecols=['ModelID']+list(targets.values())).set_index('ModelID').join(m[['StrippedCellLineName','DepmapModelType','OncotreeLineage']],how='left')
e['fusion_positive']=e.index.isin(pos.ModelID)
rows=[]
for group,df in [('All',e),('Myeloid',e[e.OncotreeLineage=='Myeloid'])]:
 for target,c in targets.items():
  p=df.loc[df.fusion_positive,c].dropna();n=df.loc[~df.fusion_positive,c].dropna()
  rows.append({'comparison':group,'target':target,'n_pos':len(p),'n_neg':len(n),'mean_pos':p.mean(),'mean_neg':n.mean(),'delta':p.mean()-n.mean(),'median_pos':p.median(),'median_neg':n.median(),'rank_biserial':100*(n.to_numpy()[:,None]>p.to_numpy()[None,:]).mean(),'p_mann_whitney':mannwhitneyu(p,n).pvalue})
r=pd.DataFrame(rows);print('PERTURBATION_COMPARISONS\n',r.to_string(index=False))
r.to_csv('analysis/data/CRISPR_fusion_vs_controls.csv',index=False)
e[e.fusion_positive].to_csv('analysis/data/CRISPR_positive_CML_records.csv')
# Paired within-cell contrasts: specificity to ABL1/BCR in contrast to similar kinase and pan-essential.
diff=e['ABL1 (25)']-e['BCR (613)'];print('K562_DIFFERENCES',e.loc['ACH-000551',['ABL1 (25)','BCR (613)','ABL2 (27)','FYN (2534)','SRC (6714)']].to_dict())
print('PAIRED_POS',e[e.fusion_positive][list(targets.values())].mean().to_dict())
