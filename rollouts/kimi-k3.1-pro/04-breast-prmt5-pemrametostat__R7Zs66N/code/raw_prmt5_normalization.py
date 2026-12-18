import pandas as pd,numpy as np,pathlib
c=pd.read_csv('/app/analysis/prmt5_raw_guide_counts.csv',index_col=0)
c=c.loc[:,~c.columns.duplicated()];print('SHAPE',c.shape)
print('GUIDES',c.columns.to_list());print('VALID',c.notna().sum().describe());print('PDNA',c[c.index.str.startswith('pDNA')].to_string())
qc=pd.read_csv('/app/analysis/depmap24q2/AchillesScreenQCReport.csv');print('QC_FIELDS',qc.columns.to_list())
print('BREAST_QC',qc[qc.ModelID.isin(['ACH-000019','ACH-000147'])].to_string(index=False))
