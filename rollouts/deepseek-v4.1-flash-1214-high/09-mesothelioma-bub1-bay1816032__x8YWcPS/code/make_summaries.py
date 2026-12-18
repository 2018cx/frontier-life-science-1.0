import pandas as pd, numpy as np, math
# Create summary of DepMap evidence from downloaded files
m=pd.read_csv('/app/analysis/raw_api/Model_24Q4.csv',low_memory=False)
effect=pd.read_csv('/app/analysis/raw_api/CRISPRGeneEffect_24Q4.csv',usecols=['Unnamed: 0','BUB1 (699)']).rename(columns={'Unnamed: 0':'ModelID','BUB1 (699)':'BUB1_effect'})
x=m.merge(effect,on='ModelID')
print('DepMap models total',len(x),'with BUB1',x.BUB1_effect.notna().sum())
meso=x[x.OncotreePrimaryDisease=='Pleural Mesothelioma']
print('MPM n',len(meso),'median',meso.BUB1_effect.median(),'mean',meso.BUB1_effect.mean(),'min',meso.BUB1_effect.min(),'max',meso.BUB1_effect.max())
print('non-MPM median',x[x.OncotreePrimaryDisease!='Pleural Mesothelioma'].BUB1_effect.median())
# screen dep mapping
s=pd.read_csv('/app/analysis/raw_api/ScreenSequenceMap_24Q4.csv')
d=pd.read_csv('/app/analysis/raw_api/ScreenGeneDependency_24Q4.csv',usecols=['Unnamed: 0','BUB1 (699)']).rename(columns={'Unnamed: 0':'ScreenID','BUB1 (699)':'BUB1_dep'})
ss=s[['ModelID','ScreenID','PassesQC']].drop_duplicates('ScreenID').merge(d,on='ScreenID'); ss=ss[ss.PassesQC==True]
sm=ss.groupby('ModelID').BUB1_dep.mean().reset_index().merge(m,on='ModelID')
print('screen-dep MPM n',len(sm[sm.OncotreePrimaryDisease=='Pleural Mesothelioma']),'median',sm[sm.OncotreePrimaryDisease=='Pleural Mesothelioma'].BUB1_dep.median())
# contacts count <=4A <=3.5A
c=pd.read_csv('/app/analysis/tables/6F7B_ligand_contacts.csv')
print('contacts <=4.5A',len(c),'<=4A',(c.min_distance_A<=4).sum(),'<=3.5A',(c.min_distance_A<=3.5).sum())
# input sizes
import os
for p in ['/app/analysis/raw_api/CRISPRGeneEffect_24Q4.csv','/app/analysis/raw_api/ScreenGeneDependency_24Q4.csv']:
 print(p,os.path.getsize(p))
