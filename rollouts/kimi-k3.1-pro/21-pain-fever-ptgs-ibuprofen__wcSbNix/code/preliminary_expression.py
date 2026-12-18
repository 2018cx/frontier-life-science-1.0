import pandas as pd, gzip, numpy as np, os, re, json
# Read two compact RNA-seq resources without external annotation inference.
df=pd.read_excel('/app/data/raw/GSE268606_Kantarci_RNAseq_FPKM.xlsx',sheet_name='FPKM')
df=df[df['Gene name'].astype(str).str.lower().isin(['ptgs1','ptgs2','ptger1','ptger2','ptger3','ptger4'])]
print('GSE268606 sensory-DRG FPKM')
print(df.to_string(index=False))
for col in df.columns[1:]: print(col,df[col].tolist())
a=pd.read_csv('/app/data/raw/GSE268585_genecounts_iSN_IS.csv.gz')
a.columns=[x.replace('"','') for x in a.columns]
df=a[a['gene_symbol'].str.upper().isin(['PTGS1','PTGS2','PTGER1','PTGER2','PTGER3','PTGER4'])]
print('\nGSE268585 iSN counts')
print(df.to_string(index=False))
# Study a controlled immune-cell source experiment as a contextual perturbation.
a=pd.read_csv('/app/data/raw/GSE131404_GEO_Cubillos_DC_IRE1_data.txt.gz',sep='\t')
print('GSE131404 shape',a.shape)
# Retrieve sequence/GTF records for known gene coordinates later: here count-table uses Ensembl, defer mapping.
