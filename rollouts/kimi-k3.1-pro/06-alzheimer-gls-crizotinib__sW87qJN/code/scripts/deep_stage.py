import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
import sys
sys.path.insert(0,'/app/analysis/scripts');from load_microarrays import read_matrix
x,m=read_matrix('/app/data/GSE106241/GSE106241_series_matrix.txt.gz');x=np.log2(x.clip(.1)).copy() if False else np.log2(x.clip(.1));m['stage']=pd.Categorical(m['braak stage'].astype(int),ordered=True)
for g,p in [('GLS','FILL_23_P39766'),('GFAP','FILL_23_P66593')]:
 m[g]=x.loc[p];print(g,pd.DataFrame({'y':m[g],'stage':m.stage}).groupby('stage',observed=False).y.agg(['count','mean','median','std']).to_string(),flush=True)
m['sex']=m['sex (1= female, 2= male)'].astype(int);m['apoe']=m['apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)'].astype(int)
fit=smf.ols('GLS ~ GFAP + age + sex + apoe + C(rna quality)',data=m).fit();print('partial GFAP/GLS',fit.params.GFAP,fit.pvalues.GFAP,'R2',fit.rsquared,flush=True)
y=m.GLS.to_numpy();rhs=m.stage.to_numpy();obs=stats.spearmanr(y,rhs).statistic;rng=np.random.default_rng(3947);arr=[stats.spearmanr(y,rng.permutation(rhs)).statistic for _ in range(2000)];print('stage permutation',obs,'two tail random p',(sum(np.abs(arr)>=abs(obs))+1)/2001,flush=True)
