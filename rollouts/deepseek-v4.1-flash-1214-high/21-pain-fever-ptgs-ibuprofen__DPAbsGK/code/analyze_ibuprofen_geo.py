import gzip,pandas as pd,numpy as np,re
from scipy import stats

def load(path):
 with gzip.open(path,'rt',errors='ignore') as f: lines=f.read().splitlines()
 i=next(i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin'))
 rows=[]
 for l in lines[i+1:]:
  if l.startswith('!series_matrix_table_end'): break
  rows.append([x.strip('"') for x in l.split('\t')])
 df=pd.DataFrame(rows[1:],columns=rows[0]).set_index('ID_REF')
 return df.apply(pd.to_numeric,errors='coerce')

# platform GPL10558 cache incomplete; retrieve exact probe annotations through NCBI GEO query for two target symbols
import requests
for gene in ['PTGS1','PTGS2']:
 # use full platform text API and search locally once complete
 pass

# Human ileum GSE108369: 4 control, 4 ibuprofen, author normalised and quantile transformed
p='/app/analysis/GSE108369_series_matrix.txt.gz'; df=load(p)
ctrl=['GSM2896257','GSM2896258','GSM2896259','GSM2896260']; ibu=['GSM2896261','GSM2896262','GSM2896263','GSM2896264']
# provisional probe IDs found from platform annotation file
for gene,probes in [('PTGS1',['ILMN_1665100','ILMN_2339835']),('PTGS2',['ILMN_1677511','ILMN_2054297'])]:
 for probe in probes:
  if probe in df.index:
   a=df.loc[probe,ctrl].astype(float).values; b=df.loc[probe,ibu].astype(float).values
   # log2 if positive
   if min(a.min(),b.min())>0: a=np.log2(a);b=np.log2(b)
   t=stats.ttest_ind(b,a,equal_var=False)
   print(gene,probe,'ctrl_mean',a.mean(),'ibu_mean',b.mean(),'log2FC',b.mean()-a.mean(),'Welch p',t.pvalue,'n',len(a),len(b))
# WT mice in GSE67306; use probe mapping from GPL6246 if obtained

# Mouse hippocampus GSE67306, WT control vs WT ibuprofen (5 vs 5; excluding APPS genotype)
pm='/app/analysis/GSE67306_series_matrix.txt.gz'; md=load(pm)
wt_ctrl=['GSM1644134','GSM1644135','GSM1644136','GSM1644137']
wt_ibu=['GSM1644139','GSM1644140','GSM1644141','GSM1644142','GSM1644143']
# Ptgs2 probe (this platform annotation), plus Ptgs1 probe if available from platform table
for gene,probe in [('Ptgs2','10350516')]:
 if probe in md.index:
  a=md.loc[probe,wt_ctrl].astype(float).values; b=md.loc[probe,wt_ibu].astype(float).values
  t=stats.ttest_ind(b,a,equal_var=False)
  print('GSE67306',gene,probe,'ctrl_mean',a.mean(),'ibu_mean',b.mean(),'log2FC',b.mean()-a.mean(),'Welch p',t.pvalue,'n',len(a),len(b))
