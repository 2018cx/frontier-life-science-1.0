import pandas as pd, re, json, os
p='/app/data/clinvar_MYH7.tsv'
df=pd.read_csv(p,sep='\t',dtype=str,low_memory=False)
print(df.shape)
print(df['Assembly'].value_counts(dropna=False).to_string())
print('\nclinical sig')
print(df['ClinicalSignificance'].value_counts().head(30).to_string())
print('\nreview')
print(df['ReviewStatus'].value_counts().head(20).to_string())
print('\ntypes')
print(df['Type'].value_counts().to_string())
print('\nphenotype HCM rows',df['PhenotypeList'].fillna('').str.contains('hypertrophic cardiomyopathy',case=False).sum())
print('unique variation',df['VariationID'].nunique(),'allele',df['#AlleleID'].nunique())
