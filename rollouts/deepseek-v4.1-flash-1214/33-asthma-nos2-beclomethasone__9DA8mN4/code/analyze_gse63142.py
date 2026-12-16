import gzip,csv,re,json,math
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
p='/app/analysis/data/GSE63142_mat.gz'
meta={}; data_start=None; probe_rows=set(['A_23_P502464']); NOS2_PROBE='A_23_P502464'
with gzip.open(p,'rt',errors='replace') as f:
 lines=f.readlines()
for l in lines:
 if l.startswith('!Sample_characteristics_ch1') and 'individual:' in l:
  vals=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
  for i,v in enumerate(vals):
   if v!='':meta[i]=v.replace('individual: ','')
 if l.startswith('"ID_REF"'): header=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
rows=[]
inside=False
for l in lines:
 if l.startswith('"ID_REF"'):inside=True;continue
 if l.startswith('!series_matrix_table_end'):break
 if inside:
  vals=l.rstrip('\n').split('\t'); pid=vals[0].strip('"'); vals=[float(x) for x in vals[1:]]
  rows.append((pid,vals))
# Sample labels map based GSM order
samples=header
labels=np.array([meta[i] for i in range(len(samples))])
arr=np.array([r[1] for r in rows]);pids=[r[0] for r in rows]
print('samples',len(samples),'probes',len(pids),'labels',dict(zip(*np.unique(labels,return_counts=True))))
print('NOS2 probe present',NOS2_PROBE in pids)
x=arr[pids.index(NOS2_PROBE)]
for grp in ['control','not severe asthmatic','severe asthmatic']:
 y=x[labels==grp];print(grp,'n',len(y),'mean',y.mean(),'sd',y.std(ddof=1),'median',np.median(y))
# comparisons Welch and Mann whitney, linear regression controlling batch? no batch metadata
for a,b in [('severe asthmatic','control'),('not severe asthmatic','control'),('severe asthmatic','not severe asthmatic')]:
 xa=x[labels==a];xb=x[labels==b];t=stats.ttest_ind(xa,xb,equal_var=False);u=stats.mannwhitneyu(xa,xb);# ranks biserial effect Hedges
 pooled=np.sqrt(((len(xa)-1)*xa.var(ddof=1)+(len(xb)-1)*xb.var(ddof=1))/(len(xa)+len(xb)-2)); d=(xa.mean()-xb.mean())/pooled;J=1-3/(4*(len(xa)+len(xb))-9)
 print(a,'vs',b,'diff',xa.mean()-xb.mean(),'t',t.statistic,'p',t.pvalue,'MWU',u.pvalue,'d',d,'g',d*J)
# test all probes: severe vs control, notsevere vs control, severe vs notsevere; BH
for a,b in [('severe asthmatic','control'),('not severe asthmatic','control'),('severe asthmatic','not severe asthmatic')]:
 maskA=labels==a;maskB=labels==b;tt=stats.ttest_ind(arr[:,maskA],arr[:,maskB],axis=1,equal_var=False);p=tt.pvalue;fdr=multipletests(p,method='fdr_bh')[1];
 print('GLOBAL',a,b,'probes',len(p),'FDR<0.05',int((fdr<.05).sum()),'FDR<0.1',int((fdr<.1).sum()),'NOS2 rank',int(np.where(np.argsort(p)==pids.index(NOS2_PROBE))[0][0])+1,'NOS2 rawp',p[pids.index(NOS2_PROBE)],'FDR',fdr[pids.index(NOS2_PROBE)])
# correlations with POSTN, CLCA1, SERPINB2 NOS2
for g,pat in [('POSTN','POSTN'),('CLCA1','CLCA1'),('SERPINB2','SERPINB2'),('IL13','IL13'),('IL4','IL4'),('IL5','IL5'),('NOS3','NOS3'),('ARG1','ARG1')]:
 # Need probe annotation locally from earlier list; save from GPL annotation file in /tmp? fetch separately later. skip unavailable
 pass
# write extracted arrays to csv
pd.DataFrame({'sample':samples,'group':labels,'NOS2':x}).to_csv('/app/analysis/data/GSE63142_NOS2_values.csv',index=False)
