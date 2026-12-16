import pandas as pd
m=pd.read_csv('/app/analysis/data/depmap24q4/Model.csv',low_memory=False)
p=pd.read_csv('/app/analysis/data/depmap24q4/OmicsProfiles.csv')
maf=pd.read_csv('/app/analysis/data/depmap24q4/OmicsSomaticMutationsMAFProfile.maf',sep='\t',comment='#',low_memory=False)
maf=maf.merge(p[['ProfileID','ModelID','Datatype']],left_on='Tumor_Sample_Barcode',right_on='ProfileID')
a=m[(m.StrippedCellLineName=='A375')&(m.OncotreePrimaryDisease=='Melanoma')]
print(a[['ModelID','CellLineName','StrippedCellLineName']].to_string(index=False))
print(maf[(maf.ModelID.isin(a.ModelID))&(maf.Hugo_Symbol=='BRAF')&(maf.Protein_Change.astype(str).str.startswith('p.V600'))][['ModelID','Protein_Change','Chromosome','Start_Position','Reference_Allele','Tumor_Seq_Allele2','Datatype']].drop_duplicates().to_string(index=False))
