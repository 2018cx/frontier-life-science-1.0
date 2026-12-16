import gzip,pandas as pd,numpy as np
from scipy import stats
f='/app/analysis/GSE12345_matrix.txt.gz'
with gzip.open(f,'rt',errors='replace') as h: lines=h.readlines()
meta={}
for l in lines:
 for key in ['!Sample_title','!Sample_geo_accession','!Sample_source_name_ch1']:
  if l.startswith(key): meta[key]=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
start=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')][0]+1
end=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_end')][0]
rows=[]
for l in lines[start:end]: rows.append([x.strip('"') for x in l.rstrip('\n').split('\t')])
df=pd.DataFrame(rows[1:],columns=rows[0])
for c in df.columns[1:]: df[c]=pd.to_numeric(df[c],errors='coerce')
probes=['209642_at','215508_at','215509_s_at','216275_at','216277_at','203755_at']
sub=df[df.ID_REF.isin(probes)].copy(); titles=meta['!Sample_title']; groups=['normal' if 'ctrl' in t.lower() else 'MPM' for t in titles]
print(pd.DataFrame({'title':titles,'group':groups}).to_string(index=False))
for p in probes:
 x=sub[sub.ID_REF==p].iloc[0,1:].astype(float).values; a=x[np.array(groups)=='MPM']; b=x[np.array(groups)=='normal']
 print(p,'MPM',a.mean(),a.std(ddof=1),'normal',b.mean(),b.std(ddof=1),'diff',a.mean()-b.mean(),'welch',stats.ttest_ind(a,b,equal_var=False),'mwu',stats.mannwhitneyu(a,b))
bp=['209642_at','215508_at','215509_s_at','216275_at','216277_at']
mat=sub[sub.ID_REF.isin(bp)].set_index('ID_REF').T.astype(float); mat['mean']=mat.mean(axis=1); mat['group']=groups
a=mat.loc[mat.group=='MPM','mean']; b=mat.loc[mat.group=='normal','mean']; print('mean',a.mean(),b.mean(),a.mean()-b.mean(),stats.ttest_ind(a,b,equal_var=False),stats.mannwhitneyu(a,b))
mat.to_csv('/app/analysis/gse12345_bub1.csv')
