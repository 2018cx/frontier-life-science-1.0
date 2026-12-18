import pandas as pd,numpy as np,gzip,re
from scipy.stats import ttest_ind,ranksums,mannwhitneyu
raw=pd.read_csv('/app/analysis/data/GSE43523_non-normalized_data.txt.gz',sep='\t')
raw.columns=[c.strip() for c in raw.columns]
# numeric signal columns and matching p-value columns
sigcols=[c for c in raw.columns if c.startswith('SAMPLE ') and 'Pval' not in c]
pcols=[c for c in raw.columns if c.startswith('Detection')]
probes=raw[raw.ID_REF.str.startswith('ILMN_')].copy()
S=probes[sigcols].astype(float).values
# own preprocessing: quantile normalization across reliable expression probes, then log2(x+1)
order=np.argsort(S,axis=0); ranks=np.empty_like(S,dtype=float)
for j in range(S.shape[1]): ranks[order[:,j],j]=np.arange(S.shape[0])
# average tied within each column via pandas rank, matching standard quantile normalization
R=pd.DataFrame(S).rank(method='average').values-1
sorted_mean=np.array([np.sort(S,axis=0)[np.round(x).astype(int).clip(0,S.shape[0]-1),np.arange(S.shape[1])].mean(axis=1) if False else 0 for x in [0]])
# equivalent: sort each col, average sorted intensities across columns, interpolate average ranks
xsort=np.sort(S,axis=0); target=xsort.mean(axis=1)
Q=np.empty_like(S)
for j in range(S.shape[1]): Q[:,j]=np.interp(R[:,j],np.arange(S.shape[0]),target)
L=np.log2(Q+1)
# author-normalized matrix
with gzip.open('/app/analysis/data/GSE43523_series_matrix.txt.gz','rt',errors='replace') as f:
 start=False; rows=[]; header=None
 for line in f:
  if line.startswith('"ID_REF"'): header=line.rstrip('\n').replace('"','').split('\t');start=True;continue
  if start and not line.startswith('!'):
   rows.append(line.rstrip('\n').replace('"','').split('\t'))
print('matrix rows',len(rows),'shape',len(rows[0]))
mx=pd.DataFrame(rows,columns=header);mx['ID_REF']=mx['ID_REF'].str.strip()
probeids={'ILMN_1673953':'primary','ILMN_2101650':'multiple_gene_mapping'}
group=np.array(['control']*5+['AR']*7)
for pid,label in probeids.items():
 i=np.where(probes.ID_REF.values==pid)[0][0]
 lo=L[i]; a=mx[mx.ID_REF==pid].iloc[0,1:].astype(float).values
 pc=probes[probes.ID_REF==pid][pcols].iloc[0].astype(float).values
 print('\n',pid,label)
 print('detection p<0.01 count/control',np.sum(pc[:5]<.01),'of 5; AR',np.sum(pc[5:]<.01),'of 7','mean p',pc.mean())
 print('raw signals',probes.loc[i,sigcols].astype(float).round(2).tolist())
 print('detection p',pc.round(4).tolist())
 print('own norm log2 control mean/sd',lo[:5].mean(),lo[:5].std(ddof=1),'AR',lo[5:].mean(),lo[5:].std(ddof=1),'difference',lo[5:].mean()-lo[:5].mean(),'Welch',ttest_ind(lo[5:],lo[:5],equal_var=False))
 print('author log2 control mean/sd',a[:5].mean(),a[:5].std(ddof=1),'AR',a[5:].mean(),a[5:].std(ddof=1),'difference',a[5:].mean()-a[:5].mean(),'Welch',ttest_ind(a[5:],a[:5],equal_var=False),'MWU',mannwhitneyu(a[5:],a[:5],alternative='two-sided'))
 # save
 np.savetxt(f'/app/analysis/gse43523_{pid}_sample_values.csv',np.c_[np.arange(12),a,lo],delimiter=',',header='sample,author_log2,own_log2',comments='')
