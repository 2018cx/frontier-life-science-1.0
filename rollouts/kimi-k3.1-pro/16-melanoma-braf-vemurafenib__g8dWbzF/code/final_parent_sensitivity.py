from pathlib import Path
from scipy.stats import mannwhitneyu
import pandas as pd
cols=Path('/app/data/depmap_CRISPRGeneEffect.csv').open().readline().strip().split(',')
x=pd.read_csv('/app/data/depmap_CRISPRGeneEffect.csv',usecols=[0,cols.index('BRAF (673)')],index_col=False).rename(columns={'Unnamed: 0':'ModelID'})
m=pd.read_csv('/app/data/depmap_Model.csv')
pos=set(pd.read_csv('/app/analysis/v600e_model_ids.csv').ModelID)
v600=set(m[m.OncotreePrimaryDisease.eq('Melanoma')].ModelID)
raw=pd.read_csv('/app/analysis/raw_braf_sequence_means.csv');raw=raw[raw.Melanoma].groupby(['ModelID','V600E'],as_index=False).BRAF_raw_log2FC.mean()
x=x[x.ModelID.isin(v600)].merge(m[['ModelID','EngineeredModel','PatientID']],on='ModelID',how='left');x['V600E']=[i in pos for i in x.ModelID]
# Prefer parental models; where parent not assayed but derivative present, retain derivative only if parent not among comparison.
frame=x.copy();frame['not_engineered_parent']=frame.EngineeredModel.isna()
for label,f,response in [('Chronos',frame[~frame.not_engineered_parent], 'BRAF (673)'),('Raw',raw[raw.ModelID.isin(set(frame.loc[~frame.not_engineered_parent,'ModelID']))],'BRAF_raw_log2FC')]:
 f=f.drop_duplicates('ModelID');a=f[f.V600E][response].dropna();b=f[~f.V600E][response].dropna()
 print(label,'non-engineered sensitivity',len(a),len(b),'median',a.median(),b.median(),'MW one-sided',mannwhitneyu(a,b,alternative='less').pvalue)
 print('excluded no parents present: original tot',len(frame),'models used',len(set(f.ModelID)))
print('Engineered model empty counts',frame.EngineeredModel.isna().value_counts().to_dict())
