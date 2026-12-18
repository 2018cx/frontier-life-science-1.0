import sys,pandas as pd,numpy as np
sys.path.insert(0,'/app/analysis/scripts');from load_microarrays import read_matrix
x,m=read_matrix('/app/data/GSE13214/GSE13214_series_matrix.txt.gz')
m['region']=np.where(m.title.str.contains('hippocampus'),'hippocampus','frontal');m['person']=m.title.str.extract(r'_([0-9]+)_(?:frontal|hippocampus)').iloc[:,0]
wide=m[['person','region','braak']].pivot(index='person',columns='region',values='braak');print(wide.head(),flush=True)
print('paired same person',wide.frontal.eq(wide.hippocampus).value_counts(),flush=True)
print('unique person-region',m[['person','region','braak']].duplicated().sum(),flush=True)
print(pd.crosstab(m.title.str.contains('rep2'),m.braak.notna()),flush=True)
print(m[m.region=='hippocampus'].title.head())
