import pandas as pd,re,numpy as np
p='/app/data/clinvar_MYH7.tsv'
df=pd.read_csv(p,sep='\t',dtype=str,low_memory=False)
df=df.rename(columns={'#AlleleID':'AlleleID'})
# one row per variation; prefer GRCh38, then GRCh37, then na
order={'GRCh38':0,'GRCh37':1,'na':2}
df['_ord']=df['Assembly'].map(order).fillna(3)
u=df.sort_values(['VariationID','_ord']).drop_duplicates('VariationID').copy()
u['hcm']=u['PhenotypeList'].fillna('').str.contains('hypertrophic cardiomyopathy',case=False,regex=False)
sig=u['ClinicalSignificance'].fillna('')
u['plp']=sig.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])
u['benign']=sig.isin(['Benign','Likely benign','Benign/Likely benign'])
u['vus']=sig.str.contains('Uncertain significance',case=False,regex=False)
u['conflicting']=sig.str.contains('Conflicting',case=False,regex=False)
print('unique',len(u),'hcm',u.hcm.sum(),'plp',u.plp.sum(),'hcm&plp',(u.hcm&u.plp).sum(),'hcm&benign',(u.hcm&u.benign).sum())
print('\nPLP by hcm')
print(pd.crosstab(u.hcm,u.plp))
print('\nPLP hcm review')
print(u.loc[u.hcm&u.plp,'ReviewStatus'].value_counts().to_string())
print('\nPLP hcm type')
print(u.loc[u.hcm&u.plp,'Type'].value_counts().to_string())
print('\nAll hcm sig')
print(u.loc[u.hcm,'ClinicalSignificance'].value_counts().to_string())
print('\nTop phenotype strings PLP hcm')
print(u.loc[u.hcm&u.plp,'PhenotypeList'].value_counts().head(20).to_string())
# parse p positions
pat=re.compile(r'p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|=)')
u['ppos']=u['Name'].str.extract(pat)[1].astype(float)
u['pchange']=u['Name'].str.extract(pat)[0]+u['Name'].str.extract(pat)[1]+u['Name'].str.extract(pat)[2]
print('\nProtein-position parsed',u.ppos.notna().sum(),'PLP hcm',u.loc[u.hcm&u.plp,'ppos'].notna().sum())
print(u.loc[u.hcm&u.plp,'ppos'].describe())
print('\nTop positions PLP HCM')
print(u.loc[u.hcm&u.plp].groupby('ppos').size().sort_values(ascending=False).head(30).to_string())
# save
u.to_csv('/app/data/clinvar_MYH7_unique.tsv',sep='\t',index=False)
