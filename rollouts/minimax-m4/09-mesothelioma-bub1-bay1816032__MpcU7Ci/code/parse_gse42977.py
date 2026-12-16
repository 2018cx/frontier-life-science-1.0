import gzip,pandas as pd,numpy as np
from scipy import stats
f='/app/analysis/GSE42977_matrix.txt.gz'
with gzip.open(f,'rt',errors='replace') as h: lines=h.readlines()
meta={}
for l in lines:
 for key in ['!Sample_title','!Sample_geo_accession','!Sample_source_name_ch1','!Sample_characteristics_ch1']:
  if l.startswith(key): meta[key]=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
start=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')][0]+1
end=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_end')][0]
rows=[]
for l in lines[start:end]: rows.append([x.strip('"') for x in l.rstrip('\n').split('\t')])
df=pd.DataFrame(rows[1:],columns=rows[0])
for c in df.columns[1:]: df[c]=pd.to_numeric(df[c],errors='coerce')
probes=['ILMN_10590','ILMN_15300']
sub=df[df.ID_REF.isin(probes)].copy(); titles=meta['!Sample_title']; src=meta['!Sample_source_name_ch1']
groups=[]
for t,s in zip(titles,src):
 if t.startswith('MPM'): groups.append('MPM')
 elif t.startswith('Normal Pleura'): groups.append('normal_pleura')
 elif t.startswith('Normal Lung'): groups.append('normal_lung')
 else: groups.append('other')
print('n',len(titles),sub.shape); print(pd.DataFrame({'title':titles,'source':src,'group':groups}).groupby('group').size())
for p in probes:
 x=sub[sub.ID_REF==p].iloc[0,1:].astype(float).values
 print('\n',p)
 for g in ['MPM','normal_pleura','normal_lung','other']:
  a=x[np.array(groups)==g]; print(g,len(a),'mean',a.mean(),'median',np.median(a),'sd',a.std(ddof=1) if len(a)>1 else np.nan)
 a=x[np.array(groups)=='MPM']; b=x[np.array(groups)=='normal_pleura']; print('diff',a.mean()-b.mean(),'welch',stats.ttest_ind(a,b,equal_var=False),'mwu',stats.mannwhitneyu(a,b))
# save
out=sub.set_index('ID_REF').T; out['group']=groups; out['title']=titles; out.to_csv('/app/analysis/gse42977_bub1.csv')
