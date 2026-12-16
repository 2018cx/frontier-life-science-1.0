import pandas as pd
from scipy.stats import mannwhitneyu
p='/app/analysis/';e=pd.read_csv(p+'CRISPRGeneEffect.csv',index_col=0);m=pd.read_csv(p+'Model.csv').set_index('ModelID');h=pd.read_csv(p+'Hotspot.csv',index_col=0)
x=e['EGFR (1956)'].rename('effect').to_frame().join(m[['DepmapModelType','CellLineName']]).join(h['EGFR (1956)'].rename('hotspot'))
y=x[x.DepmapModelType=='LUAD'];a=y[y.hotspot==2].effect.dropna();b=y[y.hotspot==0].effect.dropna();allwt=x[x.hotspot==0].effect.dropna();print('all wt',len(allwt),allwt.mean(),allwt.median());print('med diff',a.median()-b.median())
