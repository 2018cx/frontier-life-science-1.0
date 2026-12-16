import pandas as pd,numpy as np
from scipy.stats import spearmanr,mannwhitneyu
b=pd.read_csv('breast.csv',index_col=0).join(pd.read_csv('copy.csv',index_col=0)).join(pd.read_csv('rbprotein.csv',index_col=0));print(b.groupby(['ER','cn'],dropna=False).PRMT5.agg(['size','median']));print('ERpos',b.query('ER=="ERpos"').RBprotein.describe());print('paired',b.raw.count());print('raw control adjusted',b.assign(adj=b.raw-b.CommonEssential).groupby('ER').adj.median());print(b.groupby('ER').PatientID.nunique())
for k in ['ERpos','ERneg']:
 t=b[b.ER==k].groupby('PatientID').median(numeric_only=True);print(k,'protein',t.RBprotein.count(),spearmanr(t.RBprotein,t.delta,nan_policy='omit'))
 if k=='ERneg':
  for c in ['PRMT5','delta']:
   x=t[t.cn==-2][c];y=t[t.cn==0][c];print(c,x.median(),y.median(),mannwhitneyu(x,y,method='exact'))
