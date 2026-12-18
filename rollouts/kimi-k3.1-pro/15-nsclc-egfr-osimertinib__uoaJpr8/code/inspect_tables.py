import pandas as pd
profiles=pd.read_csv('/app/analysis/raw/OmicsProfiles.csv')
print('Profiles:',profiles.columns.tolist())
print(profiles.head(6).to_string(index=False))
key=['Tumor_Sample_Barcode','Protein_Change','Variant_Classification','Reference_Allele','Tumor_Seq_Allele1','Tumor_Seq_Allele2']
maf=pd.read_csv('/app/analysis/raw/OmicsSomaticMutationsMAFProfile.maf',sep='\t')
e=maf[(maf.Hugo_Symbol=='EGFR') & ((maf.Protein_Change=='p.L858R') | ((maf.Variant_Classification=='In_Frame_Del') & maf.Protein_Change.str.match('p.[ELS]7[4-9]',na=False)))]
print('\nCanonical variants:')
keys=e[key].merge(profiles[['ProfileID','Datatypes']],left_on='Tumor_Sample_Barcode',right_on='ProfileID',how='left').to_string(index=False)
print(keys)
print('\nCRISPR header/selected first columns:')
g=pd.read_csv('/app/analysis/raw/CRISPRGeneEffect.csv',nrows=0); print('columns',len(g.columns));print(g.columns[:5].tolist())
