import gzip, pandas as pd, numpy as np
from scipy import stats
f='/app/analysis/GSE2549_matrix.txt.gz'
with gzip.open(f,'rt',errors='replace') as h: lines=h.readlines()
meta={}
for l in lines:
 for key in ['!Sample_title','!Sample_geo_accession','!Sample_source_name_ch1']:
  if l.startswith(key): meta[key]= [x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
start=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')][0]+1
end=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_end')][0]
rows=[]
for l in lines[start:end]:
 v=[x.strip('"') for x in l.rstrip('\n').split('\t')]
 rows.append(v)
df=pd.DataFrame(rows[1:],columns=rows[0])
for c in df.columns[1:]: df[c]=pd.to_numeric(df[c],errors='coerce')
probes=['209642_at','215508_at','215509_s_at','216275_at','216277_at','203755_at']
sub=df[df.ID_REF.isin(probes)].copy()
titles=meta['!Sample_title']; acc=meta['!Sample_geo_accession']
print('n',len(titles),len(acc),sub.shape)
groups=[]
for t in titles:
 if t.startswith('MPM tumor'): groups.append('MPM_tumor')
 elif t.startswith('Normal Pleura'): groups.append('normal_pleura')
 elif t.startswith('Normal Lung'): groups.append('normal_lung')
 elif 'Met-5A' in t: groups.append('Met5A')
 elif 'MPM cell line' in t: groups.append('MPM_cell')
 else: groups.append('other')
print(pd.DataFrame({'acc':acc,'title':titles,'group':groups}).to_string(index=False))
for p in probes:
 r=sub[sub.ID_REF==p].iloc[0,1:].astype(float)
 x=np.log2(r.values+1)
 print('\n',p)
 for g in ['MPM_tumor','normal_pleura','normal_lung','Met5A','MPM_cell']:
  a=x[np.array(groups)==g]; print(g,len(a),'mean',a.mean(),'median',np.median(a),'sd',a.std(ddof=1) if len(a)>1 else np.nan)
 a=x[np.array(groups)=='MPM_tumor']; b=x[np.array(groups)=='normal_pleura']
 print('tumor vs pleura diff',a.mean()-b.mean(),'welch',stats.ttest_ind(a,b,equal_var=False),'mwu',stats.mannwhitneyu(a,b))
# mean BUB1 probes per sample
bp=['209642_at','215508_at','215509_s_at','216275_at','216277_at']
mat=np.log2(sub[sub.ID_REF.isin(bp)].set_index('ID_REF').T.astype(float)+1)
mat['BUB1_mean']=mat.mean(axis=1); mat['group']=groups; mat['title']=titles
print('\nBUB1 mean summary')
for g in ['MPM_tumor','normal_pleura','normal_lung','Met5A','MPM_cell']:
 a=mat.loc[mat.group==g,'BUB1_mean']; print(g,len(a),a.mean(),a.median(),a.std(ddof=1) if len(a)>1 else np.nan)
a=mat.loc[mat.group=='MPM_tumor','BUB1_mean']; b=mat.loc[mat.group=='normal_pleura','BUB1_mean']; print('diff',a.mean()-b.mean(),'welch',stats.ttest_ind(a,b,equal_var=False),'mwu',stats.mannwhitneyu(a,b))
mat.to_csv('/app/analysis/gse2549_bub1.csv')
