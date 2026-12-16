import pandas as pd,numpy as np,itertools
from scipy import stats as s
d=pd.read_csv('129164.csv',index_col=0);print(d[['title','cell type','TNIK']].to_string());g='TNIK COL1A1 COL3A1 POSTN FN1 ACTA2 SERPINE1 RPLP0'.split();a=d[g].iloc[::2].reset_index(drop=True);b=d[g].iloc[1::2].reset_index(drop=True);y=b-a;print(y.round(3));print('baseline ipf-control',a.TNIK[5:].mean()-a.TNIK[:5].mean(),s.ttest_ind(a.TNIK[5:],a.TNIK[:5],equal_var=False));
for k,x in y.items():
 null=np.array(list(itertools.product([-1,1],repeat=len(x))))@x.values;print(k,x.mean(),s.ttest_1samp(x,0).confidence_interval(),np.mean(abs(null)>=abs(x.sum())-1e-9),x[:5].mean(),x[5:].mean())
print('change vs activation',s.spearmanr(y.TNIK,y[g[1:-1]].mean(axis=1)))
d=pd.read_csv('135065.csv');print(d.groupby(['disease state','treatment'])[g+list(d.filter(regex='^P1'))].mean().round(3).to_string());print(d.groupby(['disease state','treatment']).size())
