import pandas as pd,numpy as np
from scipy import stats
# PRIDE PXD033145 BT474 proteome; find ERBB2 peptides and fold changes between groups. Need infer group design from SDRF.
import requests,io,gzip,os
u='https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/01/PXD033145/PXD033145_community_annotated.sdrf.tsv'
for tries in range(3):
 try:
  r=requests.get(u,timeout=30); print('sdrf',r.status_code,len(r.content)); open('/app/data/PXD033145_sdrf.tsv','wb').write(r.content); break
 except Exception as e: print(type(e).__name__)
if os.path.exists('/app/data/PXD033145_sdrf.tsv'):
 print(open('/app/data/PXD033145_sdrf.tsv').read()[:3000])
d=pd.read_csv('/app/data/PXD033145_proteinGroups.txt',sep='\t',low_memory=False)
row=d[d['Gene names'].fillna('').str.split(';').apply(lambda x:'ERBB2' in x)].iloc[0]
print('\nERBB2 row')
for c in d.columns:
 if c.startswith(('LFQ intensity','Intensity','Peptides','Sequence coverage')) or c in ['Protein IDs','Gene names','Protein names']:
  if c.startswith('LFQ') or c.startswith('Intensity ') or c.startswith('Peptides ') or c.startswith('Sequence coverage '):
   continue
print('ERBB2 peptides',row['Peptides'],'unique',row['Unique peptides'],'coverage',row['Sequence coverage [%]'])
for grp in ['A','B','C','D']:
 cols=[f'LFQ intensity {grp}{i}' for i in range(1,7)]; vals=row[cols].astype(float).values
 print(grp,'n detected',np.sum(vals>0),'median detected',np.median(vals[vals>0]) if np.any(vals>0) else np.nan,'values',vals)
# log2 detected LTQ stats overall? no group mapping
