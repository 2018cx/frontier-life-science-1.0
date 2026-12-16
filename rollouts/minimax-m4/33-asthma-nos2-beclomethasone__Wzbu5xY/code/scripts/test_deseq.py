import sys,pandas as pd,numpy as np
sys.path.insert(0,'/app/analysis/scripts')
from geo_matrix import read_series_matrix
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
counts=pd.read_csv('/app/data/raw/geo/GSE136587_IMSA_BAL_RAW_Counts.txt.gz',sep='\t',skiprows=1,index_col=0)
# first row was batch labels due file structure? inspect
print(counts.shape,counts.index[:3],counts.columns[:3])
meta,samples,_=read_series_matrix('/app/data/raw/geo/GSE136587_series_matrix.txt.gz')
samples['sample_id']=samples['title']
# count col prefix before _BAL_
samples['count_id']=samples['title'].map(lambda x:[c for c in counts.columns if c.startswith(x+'_BAL_')][0])
meta=pd.DataFrame({'group':samples['char_asthma_degree'].replace({'healthy':'healthy','mild/moderate':'mild','severe':'severe'}).values,
                   'sex':samples['char_gender'].values,'age':((pd.to_numeric(samples['char_age'])-pd.to_numeric(samples['char_age']).mean())/pd.to_numeric(samples['char_age']).std()).values,
                   'batch':samples['char_sequencing_batch'].values},index=samples['count_id'])
counts=counts.loc[:,meta.index].T
print(counts.shape,meta.head(),meta.group.value_counts())
keep=(counts>=10).sum(axis=0)>=3
counts=counts.loc[:,keep]
print('filtered',counts.shape)
dds=DeseqDataSet(counts=counts,metadata=meta,design='~ batch + sex + age + group',quiet=True,n_cpus=2)
dds.deseq2()
print(dds.varm['LFC'].columns)
for a,b in [('mild','healthy'),('severe','healthy'),('severe','mild')]:
 st=DeseqStats(dds,contrast=['group',a,b],quiet=True,n_cpus=2);st.summary()
 r=st.results_df
 print(a,b,r.loc[[g for g in ['NOS1','NOS2','NOS3'] if g in r.index]].to_string())
