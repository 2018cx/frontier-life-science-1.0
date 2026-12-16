import gzip,numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
path='/app/analysis/data/GSE76262_mat.gz'
with gzip.open(path,'rt',errors='replace') as f:lines=f.readlines()
titles=[x.strip('"') for x in next(l for l in lines if l.startswith('!Sample_title')).rstrip('\n').split('\t')[1:]]
labels=[]
for t in titles:
 labels.append('severe' if 'severe' in t else 'moderate' if 'moderate' in t else 'healthy control')
labels=np.array(labels)
# chars oral corticosteroids, age, sex
oral=age=sex=None
for l in lines:
 if l.startswith('!Sample_characteristics_ch1'):
  vals=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
  if vals[0].startswith('oral corticosteroid use:'):oral=vals
  elif vals[0].startswith('age:'):age=np.array([float(v.replace('age: ','')) for v in vals])
  elif vals[0].startswith('gender:'):sex=vals
oral=np.array([x.replace('oral corticosteroid use: ','') for x in oral]);sex=np.array([x.replace('gender: ','') for x in sex])
inside=False;arr=[];pids=[]
for l in lines:
 if l.startswith('"ID_REF"'):inside=True;continue
 if l.startswith('!series_matrix_table_end'):break
 if inside:
  v=l.rstrip('\n').split('\t');pids.append(v[0].strip('"'));arr.append([float(x) for x in v[1:]])
a=np.array(arr);print('shape',a.shape,'labels',dict(zip(*np.unique(labels,return_counts=True))),'oral',dict(zip(*np.unique(oral,return_counts=True))))
# probe NOS2 is 210037_PM_s_at
probe='210037_PM_s_at';x=a[pids.index(probe)]
print('NOS2 probe',probe,'present',probe in pids)
for g in ['healthy control','moderate','severe']:
 y=x[labels==g];print(g,'n',len(y),'mean',y.mean(),'sd',y.std(ddof=1),'median',np.median(y))
# Welch, MWU
for a0,b0 in [('severe','healthy control'),('moderate','healthy control'),('moderate','severe')]:
 xa=x[labels==a0];xb=x[labels==b0];t=stats.ttest_ind(xa,xb,equal_var=False);u=stats.mannwhitneyu(xa,xb);sp=np.sqrt(((len(xa)-1)*xa.var(ddof=1)+(len(xb)-1)*xb.var(ddof=1))/(len(xa)+len(xb)-2));d=(xa.mean()-xb.mean())/sp;J=1-3/(4*(len(xa)+len(xb))-9);print(a0,b0,'diff',xa.mean()-xb.mean(),'t',t.statistic,'p',t.pvalue,'MWU',u.pvalue,'d',d,'g',d*J)
# covariates status oral steroid; severe vs moderate within asthma only
import statsmodels.formula.api as smf
dx=pd.DataFrame({'NOS2':x,'group':labels,'oral':oral,'age':age,'sex':sex})
for a0,b0 in [('severe','healthy control'),('moderate','healthy control'),('severe','moderate')]:
 sub=dx[dx.group.isin([a0,b0])].copy();sub['grp']=(sub.group==a0).astype(int);mod=smf.ols('NOS2 ~ grp + age + C(sex)',data=sub).fit();print('ADJ',a0,b0,'beta',mod.params['grp'],'CI',mod.conf_int().loc['grp'].to_dict(),'p',mod.pvalues['grp'])
# oral steroid effect within asthma
sub=dx[dx.group!='healthy control'].copy();sub['ocs']=(sub.oral=='yes').astype(int);mod=smf.ols('NOS2 ~ ocs + C(sex)',data=sub).fit();print('OCS within asthma beta',mod.params['ocs'],'CI',mod.conf_int().loc['ocs'].to_dict(),'p',mod.pvalues['ocs'])
# global probes BH
for a0,b0 in [('severe','healthy control'),('moderate','healthy control'),('severe','moderate')]:
 m1=labels==a0;m2=labels==b0;tt=stats.ttest_ind(a[:,m1],a[:,m2],axis=1,equal_var=False);pv=tt.pvalue;fdr=multipletests(pv,method='fdr_bh')[1];idx=pids.index(probe);print('GLOBAL',a0,b0,'N',len(pv),'FDR<.05',int((fdr<.05).sum()),'NOS2 rawp',pv[idx],'FDR',fdr[idx],'rank',int(np.where(np.argsort(pv)==idx)[0][0])+1)
