import pandas as pd,numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score
# parse Project Score2 binary matrix (rows first 4 header rows, cols start at index3)
d=pd.read_csv('/app/data/ProjectScore2_binary_matrix.tsv',sep='\t',header=None,dtype=str)
model_names=d.iloc[0,3:].tolist(); model_ids=d.iloc[1,3:].tolist(); sources=d.iloc[2,3:].tolist(); qc=d.iloc[3,3:].tolist(); data=d.iloc[5:].copy(); data.columns=d.iloc[4,:].fillna('').tolist(); # col 0 gene id,1 symbol,2 ensembl, 3...
# Fix columns first 3
data.columns=['gene_id','symbol','ensembl_gene_id']+model_names
x=data[data.symbol=='ERBB2']; print('ERBB2 row count',len(x)); row=x.iloc[0,3:].astype(int).values
meta=pd.DataFrame({'model':model_names,'source':sources,'qc':qc,'erbb2':row}); print('models',len(meta),'qc true',sum(meta.qc.astype(str).str.upper()=='TRUE'))
print('ERBB2 essential calls',meta.erbb2.sum(),'of',len(meta),'fraction',meta.erbb2.mean())
# breast models: use model list annotations
import requests,io,gzip
r=requests.get('https://cog.sanger.ac.uk/cmp/download/model_list_latest.csv.gz',timeout=60); print('model list',r.status_code,len(r.content)); open('/app/data/model_list_latest.csv.gz','wb').write(r.content)
ml=pd.read_csv(io.BytesIO(r.content),compression='gzip'); print(ml.columns.tolist()[:30]); print(ml.shape)
