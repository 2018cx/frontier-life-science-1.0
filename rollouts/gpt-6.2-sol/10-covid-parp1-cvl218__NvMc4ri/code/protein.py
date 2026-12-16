from pathlib import Path
from itertools import combinations
import pandas as pd,numpy as np
from scipy.stats import ttest_ind
D=Path('data/raw'); A='PXD021152'
pg=pd.read_csv(D/(A+'_proteinGroups.txt'),sep='\t'); l=pd.read_csv(D/(A+'_labels.csv'),header=None,index_col=0)
pg=pg[(pg[['Reverse','Potential contaminant','Only identified by site']]!='+').all(axis=1)]
cols=['Reporter intensity corrected '+str(i) for i in l.loc['Channel Number'].astype(int)]
r=pg[cols].replace(0,np.nan); r.columns=l.loc['Timepoint'].values
ref=r.dropna(); med=np.log2(ref).median(); assert len(ref)>100
norm=np.log2(r)-med
sel=pg[pg['Protein IDs'].str.contains(r'\|P09874\|')]; assert len(sel)==1
ids=sel.iloc[0]['Peptide IDs']; print('Proteins retained / complete:',len(pg),len(ref),'PARP1 peptides:',ids); 
if (D/(A+'_peptides.txt')).exists():
 pep=pd.read_csv(D/(A+'_peptides.txt'),sep='\t',low_memory=False); pp=pep.loc[pep.id.isin([int(i) for i in str(ids).split(';')])]; print(pp[[k for k in ['id','Sequence','Proteins','Unique (Groups)','Start position','End position'] if k in pp]].to_string(index=False))
ix=sel.index[0]; y=norm.loc[ix]; q=r.loc[ix]; print('PARP1 q-value',sel['Q-value'].iloc[0]); print(pd.DataFrame({'PARP1_raw':q,'PARP1_log2_centered':y,'median':med}).round(4).to_string());
mock=y[y.index.str.startswith('24h_Mock')].values; inf=y[y.index.str.match(r'24h_[ABC]$')].values; dd=inf.mean()-mock.mean(); a=np.r_[inf,mock]; p=np.mean([abs(a[list(s)].mean()-a[list(set(range(6))-set(s))].mean())>=abs(dd)-1e-10 for s in combinations(range(6),3)]); print('24h infected vs same-time mock median-centered log2 difference, ttest, label exact p:',dd,ttest_ind(inf,mock,equal_var=False),p); print('Unnormalized 24h log2 ratio',np.log2(q[q.index.str.match(r'24h_[ABC]$')]).mean()-np.log2(q[q.index.str.startswith('24h_Mock')]).mean())
