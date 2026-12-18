import pandas as pd,numpy as np
from scipy import stats
p='/app/data/depmap/CRISPRGeneEffect.csv';h=pd.read_csv(p,nrows=0).columns
first=h[0];print('INDEX_NAME',first)
e=pd.read_csv(p,index_col=0,usecols=lambda x:x.startswith('ERBB2') or x==first).rename(columns={first:'ModelID',next(x for x in h if x.startswith('ERBB2')):'ERBB2'});e=e.set_index('ModelID')
m=pd.read_csv('/app/data/depmap/Model.csv').set_index('ModelID');e=e.join(m[['CellLineName','StrippedCellLineName','OncotreeLineage','CCLEName','PrimaryOrMetastasis']])
e.to_csv('/app/analysis/tables/ERBB2_DepMap24Q2_effects.csv');b=e[e.OncotreeLineage=='Breast'].sort_values('ERBB2')
print('ALL_N',len(e),'missing',e.ERBB2.isna().sum(),'median',e.ERBB2.median(),'fraction_<-1',np.mean(e.ERBB2<-1),'fraction_<-0.5',np.mean(e.ERBB2<-.5))
print('BREAST_N',len(b),'median',b.ERBB2.median(),'range',b.ERBB2.min(),b.ERBB2.max());print(b.to_string())
print('breast_minus_all',stats.mannwhitneyu(b.ERBB2,e[e.OncotreeLineage!='Breast'].ERBB2))
