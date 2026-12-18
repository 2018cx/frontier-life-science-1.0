import pandas as pd
root='/app/analysis/depmap24q2/'
m=pd.read_csv(root+'Model.csv')
m=m[(m.OncotreeLineage=='Breast') | m.OncotreePrimaryDisease.str.contains('Breast',case=False,na=False)]
cols=['ModelID','CellLineName','DepmapModelType','OncotreeLineage','OncotreePrimaryDisease','OncotreeSubtype','LegacyMolecularSubtype','LegacySubSubtype','LegacyMolecularSubtype','PatientMolecularSubtype']
print('BREAST',len(m));print(m[cols].to_string(index=False))
for f in ['CRISPRGeneEffect.csv','OmicsExpressionProteinCodingGenesTPMLogp1.csv']:
 d=pd.concat(pd.read_csv(root+f,usecols=[0],chunksize=100)); print(f,'n',len(d),'BREAST',d['Unnamed: 0'].isin(m.ModelID).sum())
cols=['Unnamed: 0','PRMT5 (10419)','RB1 (5925)','ESR1 (2099)','WEE1 (7465)']
d=pd.read_csv(root+'CRISPRGeneEffect.csv',usecols=lambda c:c in cols);d=d[d['Unnamed: 0'].isin(m.ModelID)]
print(d.to_string(index=False))
d.to_csv('/app/analysis/breast_effects.csv',index=False)
