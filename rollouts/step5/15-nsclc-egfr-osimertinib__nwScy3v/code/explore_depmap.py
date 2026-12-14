import pandas as pd, numpy as np, re, json
from pathlib import Path
P=Path('/app/data/raw/depmap24q4')
model=pd.read_csv(P/'Model.csv',low_memory=False)
print('model shape',model.shape)
print('lineages',model.OncotreeLineage.value_counts().head(15).to_string())
luad=model[(model.OncotreeLineage=='Lung') & model.OncotreeSubtype.fillna('').str.contains('Adenocarcinoma',case=False)]
print('\nLUAD candidates',len(luad));print(luad[['ModelID','CellLineName','OncotreeCode','OncotreeSubtype','ModelType','DepmapModelType','Age','Sex']].to_string(index=False))
cols=['ModelID','HugoSymbol','ProteinChange','DNAChange','AF','DP','RefCount','AltCount','VariantType','VariantInfo','VepImpact','VepSomatic','Rescue','RescueReason','Exon','EntrezGeneID']
mut=pd.read_csv(P/'OmicsSomaticMutations.csv',usecols=cols,low_memory=False)
print('\nmutation shape',mut.shape,'rescue',mut.Rescue.value_counts(dropna=False).to_dict())
egfr=mut[(mut.HugoSymbol=='EGFR') & mut.ModelID.isin(luad.ModelID)]
print('EGFR records',len(egfr),'models',egfr.ModelID.nunique())
print(egfr[['ModelID','ProteinChange','DNAChange','AF','DP','VariantType','VariantInfo','VepImpact','VepSomatic','Rescue','RescueReason','Exon']].sort_values(['ModelID','ProteinChange']).to_string(index=False))
# all lung EGFR records for later
egfr_all=mut[(mut.HugoSymbol=='EGFR') & mut.ModelID.isin(model.loc[model.OncotreeLineage=='Lung','ModelID'])]
egfr_all.to_csv('/app/analysis/tables/egfr_lung_mutations_raw.csv',index=False)
# selected genes from wide matrices
ge=pd.read_csv(P/'CRISPRGeneEffect.csv',usecols=lambda x:x=='Unnamed: 0' or x.startswith(('EGFR ','KRAS ','BRAF ','ERBB2 ','MET ','TP53 ','STK11 ','KEAP1 ','PIK3CA ','PTEN ','CDKN2A ','RB1 ','SMARCA4 ','RPL5 ','RPL11 ','POLR2A ','PLK1 ','PSMA1 ','PSMB5 ','RPS2 ','RPS3 ','AARS1 ','AAMP ')))
ge=ge.rename(columns={'Unnamed: 0':'ModelID'}).set_index('ModelID')
print('\ngene effect selected',ge.shape,ge.columns.tolist())
ex=pd.read_csv(P/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=lambda x:x=='Unnamed: 0' or x.startswith(('EGFR ','KRAS ','BRAF ','ERBB2 ','MET ','TP53 ','STK11 ','KEAP1 ','PIK3CA ','PTEN ','CDKN2A ','RB1 ','SMARCA4 ')))
ex=ex.rename(columns={'Unnamed: 0':'ModelID'}).set_index('ModelID')
cn=pd.read_csv(P/'OmicsCNGene.csv',usecols=lambda x:x=='Unnamed: 0' or x.startswith(('EGFR ','KRAS ','BRAF ','ERBB2 ','MET ')))
cn=cn.rename(columns={'Unnamed: 0':'ModelID'}).set_index('ModelID')
for name,d in [('effect',ge),('expression',ex),('cn',cn)]:
 print(name,d.shape,'LUAD overlap',d.index.isin(luad.ModelID).sum(),'EGFR col',[c for c in d if c.startswith('EGFR ')])
print('\nEGFR effect/expression/CN in LUAD')
x=luad.set_index('ModelID')[['CellLineName','OncotreeSubtype','Age','Sex']].join(ge[[c for c in ge if c.startswith('EGFR ')][0]]).join(ex[[c for c in ex if c.startswith('EGFR ')][0]]).join(cn[[c for c in cn if c.startswith('EGFR ')][0]])
print(x.describe(include='all').to_string())
