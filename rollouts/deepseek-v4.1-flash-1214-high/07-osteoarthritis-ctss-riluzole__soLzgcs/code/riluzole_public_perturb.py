import pandas as pd,numpy as np
from scipy import stats
# GSE309506 paired 10 motor neuron donors DMSO vs riluzole
z=pd.read_csv('/app/data/geo/GSE309506_Riluzole_treatment_raw_counts.txt.gz',sep='\t',index_col=0)
z.index=z.index.astype(str).str.split('.').str[0]
z=z.groupby(level=0).sum()
norm=np.log1p(z.div(z.sum(0),axis=1)*1e4)
d=norm.filter(like='DMSO_').values; r=norm.filter(like='Riluzole_').values
delta=r-d
t,p=stats.ttest_rel(r,d,axis=1); p=np.where(np.isfinite(p),p,1.0)
q=pd.Series(stats.false_discovery_control(p),index=z.index)
print('GSE309506 genes',len(z),'CTSS present','ENSG00000163131' in z.index)
if 'ENSG00000163131' in z.index:
 i=z.index.get_loc('ENSG00000163131');print('CTSS mean DMSO',d[i].mean(),'riluzole',r[i].mean(),'delta',delta[i].mean(),'paired_t p',p[i],'FDR',q.iloc[i])
 print('CTSS individual pairs',np.round(d[i],3),np.round(r[i],3))
# GSE96653 ILMN probes symbol CTSS MDA-MB-231 vehicle vs riluzole overnight 3 each
x=pd.read_csv('/app/data/geo/GSE96653_non_normalized.txt.gz',sep='\t',index_col=0)
print('\nGSE96653 shape',x.shape,'CTSS',sum(x.SYMBOL=='CTSS'))
if sum(x.SYMBOL=='CTSS'):
 xx=x[x.SYMBOL=='CTSS']; v=xx.filter(like='Vehicle').filter(like='AVG'); rr=xx.filter(like='Riluzole').filter(like='AVG')
 print(xx[['SYMBOL']+list(v.columns)+list(rr.columns)].to_string())
 print('mean veh',v.values.mean(),'ril',rr.values.mean(),'t',stats.ttest_ind(rr.values.ravel(),v.values.ravel()).statistic,'p',stats.ttest_ind(rr.values.ravel(),v.values.ravel()).pvalue)
