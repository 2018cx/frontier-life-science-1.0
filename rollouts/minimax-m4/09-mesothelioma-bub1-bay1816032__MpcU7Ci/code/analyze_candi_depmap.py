import csv, pandas as pd, numpy as np, json
from scipy import stats
f='/app/analysis/CanDI_CRISPR_gene_effect.csv'
with open(f,newline='') as h:
 r=csv.reader(h); header=next(r); row=None
 for x in r:
  if x and x[0]=='BUB1': row=x; break
print('columns',len(header),'row',len(row),'gene',row[0])
vals=pd.DataFrame({'DepMap_ID':header[1:],'BUB1_chronos':pd.to_numeric(row[1:],errors='coerce')})
print(vals.head(),vals.shape,vals.BUB1_chronos.describe())
info=pd.read_csv('/app/analysis/CanDI_sample_info.tsv',sep='\t')
print(info.shape,info.columns.tolist())
# identify MPM
for c in info.columns:
 if info[c].astype(str).str.contains('mesothelioma',case=False,na=False).any():
  print('mesothelioma col',c,info.loc[info[c].astype(str).str.contains('mesothelioma',case=False,na=False),['DepMap_ID','cell_line_name','stripped_cell_line_name','primary_disease','Subtype','lineage','lineage_subtype']].to_string(index=False))
# merge
m=vals.merge(info,on='DepMap_ID',how='left')
print('merged',m.shape,'missing info',m.cell_line_name.isna().sum())
# broad MPM definitions
mask=m.astype(str).apply(lambda col: col.str.contains('mesothelioma',case=False,na=False)).any(axis=1)
mpm=m[mask].copy(); print('\nMPM candidates',len(mpm)); print(mpm[['DepMap_ID','cell_line_name','stripped_cell_line_name','primary_disease','Subtype','lineage','lineage_subtype','BUB1_chronos']].to_string(index=False))
# all lines with BUB1 values
print('\nBUB1 overall n',m.BUB1_chronos.notna().sum(),'mean',m.BUB1_chronos.mean(),'median',m.BUB1_chronos.median(),'min',m.BUB1_chronos.min(),'max',m.BUB1_chronos.max())
# compare MPM vs non-MPM
x=m.loc[mask,'BUB1_chronos'].dropna(); y=m.loc[~mask,'BUB1_chronos'].dropna()
print('MPM n',len(x),'mean',x.mean(),'median',x.median(),'sd',x.std(ddof=1),'nonMPM n',len(y),'mean',y.mean(),'median',y.median(),'sd',y.std(ddof=1))
print('welch',stats.ttest_ind(x,y,equal_var=False),'mwu',stats.mannwhitneyu(x,y,alternative='two-sided'))
# lineage distributions
m['is_mpm']=mask
print('\nlineage counts MPM'); print(m.loc[mask,'lineage'].value_counts(dropna=False).to_string())
# compare to all non-MPM and to other solid tumors
# common essential reference: BUB1 dependency threshold
for thr in [-0.5,-0.75,-1.0]: print('threshold',thr,'MPM',int((x<thr).sum()),'/',len(x),'nonMPM',int((y<thr).sum()),'/',len(y))
# save
m.to_csv('/app/analysis/candi_depmap_bub1_merged.csv',index=False)
