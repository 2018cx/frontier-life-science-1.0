import pandas as pd,gzip,numpy as np
from scipy import stats
import statsmodels.formula.api as smf
p='/app/analysis/data/GSE295743_tpm.txt.gz'
df=pd.read_csv(p,sep='\t');print('shape',df.shape,'treat',df.treatment.value_counts().to_dict(),'times',df.time.value_counts().to_dict(),'genes',df.Gene.nunique())
x=df[df.Gene=='NOS2'].copy();print('NOS2 rows',len(x));print(x.groupby(['treatment','time']).tpm.agg(['count','mean','std','median']).to_string())
# paired by replicate/time across treatments
piv=x.pivot_table(index=['rep','time'],columns='treatment',values='tpm')
for comp in [('Bud','NS'),('IL1B + Bud','IL1B'),('IL1B','NS'),('IL1B + Bud','NS')]:
 d=piv[comp[0]]-piv[comp[1]];print('paired',comp,'n',d.notna().sum(),'mean delta',d.mean(),'sd',d.std(),'paired1samp',stats.ttest_1samp(d.dropna(),0))
# compare treatment effect by time; NOS2 TPM maybe paired diff
print('\nby time contrasts')
for t,g in piv.groupby(level='time'):
 print('time',t,'n',len(g),'NS',g.NS.mean(),'Bud',g.Bud.mean(),'IL1B',g.IL1B.mean(),'IL1B + Bud',g['IL1B + Bud'].mean())
# log1p tpm paired analysis
lp=np.log2(x.tpm+1);x['y']=lp;piv2=x.pivot_table(index=['rep','time'],columns='treatment',values='y')
for comp in [('Bud','NS'),('IL1B + Bud','IL1B'),('IL1B','NS'),('IL1B + Bud','NS')]:
 d=piv2[comp[0]]-piv2[comp[1]];print('log paired',comp,'n',d.notna().sum(),'mean',d.mean(),'p',stats.ttest_1samp(d.dropna(),0).pvalue)
# report NOS2 stats globally: compare each treatment vs NS at each time with unpaired t and BH?
res=[]
for t in sorted(x.time.unique()):
 for tr in ['Bud','IL1B','IL1B + Bud']:
  a=x[(x.time==t)&(x.treatment==tr)].y;b=x[(x.time==t)&(x.treatment=='NS')].y;r=stats.ttest_ind(a,b,equal_var=False);res.append((t,tr,a.mean()-b.mean(),r.statistic,r.pvalue))
print(pd.DataFrame(res,columns=['time','tr','diff','t','p']).to_string(index=False))
