import pandas as pd
from pathlib import Path
cols=Path('/app/data/depmap_CRISPRGeneEffect.csv').open().readline().strip().split(',')
selected=[i for i,s in enumerate(cols) if s.startswith(('BRAF (','RAF1 (','KRAS (','MAP2K1 ('))]
print('positions',[(i,cols[i]) for i in [0]+selected])
e=pd.read_csv('/app/data/depmap_CRISPRGeneEffect.csv',usecols=[0]+selected)
e.columns=['ModelID']+e.columns.tolist()[1:]
e=e.rename(columns={s:s.split(' ')[0] for s in e.columns if ' (' in s})
e.to_csv('/app/analysis/depmap_selected_genes.csv',index=False)
print('selected',e.shape,e.head().to_string(index=False))
m=pd.read_csv('/app/data/depmap_Model.csv')
p=pd.read_csv('/app/data/depmap_OmicsProfiles.csv').query('Datatype in ["wes","wgs"]')
v=pd.read_csv('/app/data/depmap_OmicsSomaticMutationsMAFProfile.maf',sep='\t',usecols=['Hugo_Symbol','Protein_Change','Tumor_Sample_Barcode'])
v=v.query('Hugo_Symbol=="BRAF" and Protein_Change=="p.V600E"').merge(p[['ProfileID','ModelID']],left_on='Tumor_Sample_Barcode',right_on='ProfileID')
v[['ModelID']].drop_duplicates().assign(V600E=True).to_csv('/app/analysis/v600e_model_ids.csv',index=False)
x=e.merge(m).merge(v[['ModelID']].drop_duplicates().assign(V600E=True),how='left')
x.V600E=x.V600E.fillna(False)
x.to_csv('/app/analysis/depmap_labeled_selected_genes.csv',index=False)
from scipy.stats import mannwhitneyu
mel=x[x.OncotreePrimaryDisease.eq('Melanoma')]
print('mel groups\n',mel.groupby('V600E').BRAF.agg(['count','mean','median','std']))
print(mel[['ModelID','CellLineName','V600E','BRAF']].sort_values('BRAF').to_string(index=False))
print('mut vs not MW',mannwhitneyu(mel[mel.V600E].BRAF,mel[~mel.V600E].BRAF,alternative='less'))
print('RAF1\n',mel.groupby('V600E').RAF1.agg(['mean','median']))
print('MAP2K1\n',mel.groupby('V600E').MAP2K1.agg(['mean','median']))
