import pandas as p
x=p.read_csv('sk9.gz',sep='\t',low_memory=False);x['id']=x['sample'].str[:12];b=x[x.gene=='BRAF'];print(b.Amino_Acid_Change.value_counts().head());print(b[b.Amino_Acid_Change=='p.V600E'].groupby(['chr','start','reference','alt']).size());print(b[b.Amino_Acid_Change=='p.V600E'].DNA_VAF.describe());print(x.id.nunique())
