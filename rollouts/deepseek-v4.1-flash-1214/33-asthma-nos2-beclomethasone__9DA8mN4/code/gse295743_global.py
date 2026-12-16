import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
df=pd.read_csv('/app/analysis/data/GSE295743_tpm.txt.gz',sep='\t')
sub=df[df.treatment.isin(['IL1B','IL1B + Bud'])]
p=sub.pivot_table(index=['Gene','rep','time'],columns='treatment',values='tpm',aggfunc='first').reset_index()
p=p.dropna(subset=['IL1B','IL1B + Bud'])
p['y']=np.log2(p['IL1B + Bud']+1)-np.log2(p['IL1B']+1)
for t in [1,2,6,12,24]:
 x=p[p.time==t].copy()
 grp=x.groupby('Gene').y
 n=grp.count();mean=grp.mean();sd=grp.std(ddof=1)
 tstat=mean/(sd/np.sqrt(n));pv=2*stats.t.sf(np.abs(tstat),n-1)
 out=pd.DataFrame({'delta_log2':mean,'t':tstat,'p':pv}).dropna()
 out['fdr']=multipletests(out.p.values,method='fdr_bh')[1]
 row=out[out.index=='NOS2']
 print('time',t,row.to_string(),'rank',int((out.p<row.p.iloc[0]).sum())+1,'of',len(out),'FDR<.05',int((out.fdr<.05).sum()),'genes',len(out))
