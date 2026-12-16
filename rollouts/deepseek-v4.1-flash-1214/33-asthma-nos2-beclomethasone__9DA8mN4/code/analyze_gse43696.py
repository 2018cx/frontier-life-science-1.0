import gzip,numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
path='/app/analysis/data/GSE43696_mat.gz'; probe='A_23_P502464'
with gzip.open(path,'rt',errors='replace') as f:lines=f.readlines()
labels=[];gender=[];age=[]
for l in lines:
 if l.startswith('!Sample_characteristics_ch1'):
  vals=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
  if vals[0].startswith('disease state:'):labels=[v.replace('disease state: ','') for v in vals]
  elif vals[0].startswith('gender:'):gender=[v.replace('gender: ','') for v in vals]
  elif vals[0].startswith('age:'):age=np.array([float(v.replace('age: ','')) for v in vals])
header=[x.strip('"') for x in next(l for l in lines if l.startswith('"ID_REF"')).rstrip('\n').split('\t')[1:]]
pids=[];arr=[];inside=False
for l in lines:
 if l.startswith('"ID_REF"'):inside=True;continue
 if l.startswith('!series_matrix_table_end'):break
 if inside:
  v=l.rstrip('\n').split('\t');pids.append(v[0].strip('"'));arr.append([float(x) for x in v[1:]])
a=np.array(arr);labels=np.array(labels)
x=a[pids.index(probe)]
print('samples',len(header),'probes',len(pids),'labels',dict(zip(*np.unique(labels,return_counts=True))))
for g in ['Control','Moderate Asthma','Severe Asthma']:
 y=x[labels==g];print(g,'n',len(y),'mean',y.mean(),'sd',y.std(ddof=1),'median',np.median(y))
# Welch t, MWU, linear model with age+sex (statsmodels OLS)
import statsmodels.formula.api as smf
dfx=pd.DataFrame({'NOS2':x,'group':labels,'sex':gender,'age':age})
for a0,b0 in [('Severe Asthma','Control'),('Moderate Asthma','Control'),('Severe Asthma','Moderate Asthma')]:
 xa=x[labels==a0];xb=x[labels==b0];t=stats.ttest_ind(xa,xb,equal_var=False);u=stats.mannwhitneyu(xa,xb);sp=np.sqrt(((len(xa)-1)*xa.var(ddof=1)+(len(xb)-1)*xb.var(ddof=1))/(len(xa)+len(xb)-2));d=(xa.mean()-xb.mean())/sp;J=1-3/(4*(len(xa)+len(xb))-9)
 sub=dfx[dfx.group.isin([a0,b0])].copy();sub['grp']=(sub.group==a0).astype(int)
 mod=smf.ols('NOS2 ~ grp + age + C(sex)',data=sub).fit();print('ADJ',a0,'vs',b0,'beta',mod.params['grp'],'CI',mod.conf_int().loc['grp'].tolist(),'p',mod.pvalues['grp'])
 print(a0,'vs',b0,'diff',xa.mean()-xb.mean(),'Welch t',t.statistic,'p',t.pvalue,'MWU',u.pvalue,'d',d,'g',d*J)
# global probes with BH and covariates for severe vs control
for a0,b0 in [('Severe Asthma','Control'),('Moderate Asthma','Control'),('Severe Asthma','Moderate Asthma')]:
 maskA=labels==a0;maskB=labels==b0;tt=stats.ttest_ind(a[:,maskA],a[:,maskB],axis=1,equal_var=False);p=tt.pvalue;fdr=multipletests(p,method='fdr_bh')[1];idx=pids.index(probe)
 print('GLOBAL',a0,b0,'N',len(p),'FDR<.05',int((fdr<.05).sum()),'NOS2 rawp',p[idx],'FDR',fdr[idx],'rank',int(np.where(np.argsort(p)==idx)[0][0])+1)
# correlations selected probes
for name,pid in [('NOS3','A_23_P70849'),('ARG1','A_23_P111321'),('CLCA1','A_23_P51217'),('SERPINB2','A_24_P245379'),('POSTN','A_24_P347411'),('IL13','A_23_P251031')]:
 y=a[pids.index(pid)];print('CORR all',name,'spearman',stats.spearmanr(x,y).statistic,'p',stats.spearmanr(x,y).pvalue)
 m=labels!='Control';print('CORR asthma',name,'spearman',stats.spearmanr(x[m],y[m]).statistic,'p',stats.spearmanr(x[m],y[m]).pvalue)
