import pandas as pd, numpy as np
from scipy.stats import ttest_ind
p='/app/analysis/GSE58434_All_Sample_FPKM_Matrix.txt.gz'
df=pd.read_csv(p,sep='\t',compression='gzip')
for gene in ['ADRB2','ADRB1','ADRB3']:
 rows=df[df['gene_short_name'].astype(str).str.upper()==gene]
 print('\nGENE',gene,'rows',len(rows))
 for _,r in rows.iterrows():
  for g in ['Control_Baseline','Asthma_Baseline','Control_Albuterol','Asthma_Albuterol']:
   val=r[g+'_FPKM']; lo=r[g+'_conf_lo']; hi=r[g+'_conf_hi']; status=r[g+'_status']
   print(g,'FPKM',val,'Cuffdiff interval',lo,hi,'status',status)
