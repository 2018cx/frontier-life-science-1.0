import gzip,re,os
import pandas as pd, numpy as np
from scipy import stats
f='/app/analysis/GSE29370_matrix.txt.gz'
meta={}
with gzip.open(f,'rt',errors='replace') as h:
    lines=h.readlines()
for l in lines:
    if l.startswith('!Sample_title'):
        meta['title']=l.rstrip('\n').split('\t')[1:]
    if l.startswith('!Sample_geo_accession'):
        meta['acc']=l.rstrip('\n').split('\t')[1:]
    if l.startswith('!Sample_source_name_ch1'):
        meta['source']=l.rstrip('\n').split('\t')[1:]
# parse table
start=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')][0]+1
end=[i for i,l in enumerate(lines) if l.startswith('!series_matrix_table_end')][0]
rows=[]
for l in lines[start:end]:
    vals=l.rstrip('\n').split('\t')
    vals=[v.strip('"') for v in vals]
    rows.append(vals)
df=pd.DataFrame(rows[1:],columns=rows[0])
for c in df.columns[1:]: df[c]=pd.to_numeric(df[c],errors='coerce')
probes=['209642_at','215508_at','215509_s_at','216275_at','216277_at','203755_at']
sub=df[df.ID_REF.isin(probes)].copy()
print('metadata',meta)
print(sub.to_string(index=False))
# sample group by title/source
samples=meta['acc']; titles=meta['title']; sources=meta['source']
groups=[]
for t,s in zip(titles,sources):
    if 'normal pleura' in s.lower() or 'reactive mesothelial' in s.lower(): groups.append('normal')
    elif 'malignant' in s.lower(): groups.append('MPM')
    else: groups.append('other')
print(pd.DataFrame({'sample':samples,'title':titles,'source':sources,'group':groups}).to_string(index=False))
for p in probes:
    x=sub[sub.ID_REF==p].iloc[0,1:].values.astype(float)
    g=np.array(groups)
    a=x[g=='normal']; b=x[g=='MPM']
    print('\n',p,'normal',a,'MPM n',len(b),'mean normal',a.mean(),'mean MPM',b.mean(),'diff',b.mean()-a.mean())
    print('welch',stats.ttest_ind(b,a,equal_var=False),'mwu',stats.mannwhitneyu(b,a,alternative='two-sided'))
    print('normal sd',a.std(ddof=1),'MPM sd',b.std(ddof=1))
# per-sample average of BUB1 probes (exclude BUB1B)
bp=['209642_at','215508_at','215509_s_at','216275_at','216277_at']
mat=sub[sub.ID_REF.isin(bp)].set_index('ID_REF').T
mat['BUB1_mean']=mat.mean(axis=1)
mat['group']=groups; mat['title']=titles
print('\nper sample'); print(mat.to_string())
a=mat.loc[mat.group=='normal','BUB1_mean']; b=mat.loc[mat.group=='MPM','BUB1_mean']
print('mean probe avg normal',a.mean(),'MPM',b.mean(),'diff',b.mean()-a.mean(),'welch',stats.ttest_ind(b,a,equal_var=False),'mwu',stats.mannwhitneyu(b,a))
mat.to_csv('/app/analysis/gse29370_bub1.csv')
