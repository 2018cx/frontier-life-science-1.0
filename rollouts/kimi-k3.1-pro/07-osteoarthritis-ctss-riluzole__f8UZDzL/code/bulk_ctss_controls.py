import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import spearmanr,mannwhitneyu,ttest_1samp
import statsmodels.api as sm
from statsmodels.formula.api import ols
m=pd.read_csv('/app/analysis/results/GSE114007_metadata.csv',index_col=0)
x=pd.read_csv('/app/analysis/results/GSE114007_markers_logcpm.csv',index_col=0)
# Correlation within OA and residualized age/sex effect (no cause inferred).
for group in ['OA','Control']:
 print(group)
 for g in [g for g in ['MMP13','MMP3','MMP1','ADAMTS4','ADAMTS5','ACAN','COL2A1','COL1A1','SOX9'] if g in x.index]:
  print(g,*spearmanr(x.loc['CTSS',m.disease==group],x.loc[g,m.disease==group]))
res=[]
for gene in ['CTSS','MMP13','MMP3','ADAMTS4','ADAMTS5']:
 y=x.loc[gene,m.index]
 model=ols('y ~ age + sex + disease',pd.concat([m, y.rename('y')],axis=1)).fit()
 fit1=model.resid
 mod2=ols('MMP13 ~ age + sex + disease',pd.concat([m,x.loc['MMP13',m.index].rename('MMP13')],axis=1)).fit()
 # Within donors separate module compositional correlation; no family false independent tests.
 print('CTSS marker residuals',spearmanr(model.resid,mod2.resid))
print('Age/sex CTSS OLS',ols('CTSS ~ age + sex',pd.concat([m,x.loc['CTSS',m.index].rename('CTSS')],axis=1)).fit().summary().tables[1])
