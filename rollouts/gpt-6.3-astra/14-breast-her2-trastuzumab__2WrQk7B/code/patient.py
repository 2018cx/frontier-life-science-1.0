import pandas as pd,gzip,scipy.stats as st,numpy as np,io
from statsmodels.stats.proportion import proportion_confint

def read(f,genes):
 with gzip.open(f,'rt') as x:
  return pd.read_csv(io.StringIO(next(x)+''.join(l for l in x if l.split('\t')[0] in genes)),sep='\t',index_col=0).T
c=read('cna.gz',['ERBB2','GRB7','STARD3','TP53','BRCA1','PGAP3']);r=read('xena',['ERBB2','ESR1','GRB7','EGFR']);p=read('rppa.gz',['HER2-M-V','HER2_pY1248-R-C','HER2_pY1248-R-V','EGFR-R-V','Akt_pS473-R-V','MAPK_pT202_Y204-R-V']);d=c.join(r.add_prefix('rna_')).join(p);d=d[d.index.str.endswith('-01')];assert d.index.str[:12].is_unique;d.to_csv('tumours.csv');a=d.ERBB2==2;print(len(d),a.sum(),a.mean(),proportion_confint(a.sum(),len(a),method='wilson'));print(d.groupby('ERBB2').rna_ERBB2.agg(['size','count','median']));print((d[a].iloc[:,:6]==2).mean());
for col in d.columns[6:]:
 x=d[col][a].dropna();y=d[col][~a].dropna();print(col,len(x),len(y));
 if len(x)*len(y):
  u,pv=st.mannwhitneyu(x,y);print('medians,auc,p',x.median(),y.median(),u/len(x)/len(y),pv,'above control q95',y.quantile(.95),(x>y.quantile(.95)).sum())
print(d[['rna_ERBB2','HER2-M-V','HER2_pY1248-R-C']].dropna().shape,d[['rna_ERBB2','HER2-M-V','HER2_pY1248-R-C']].dropna().corr(method='spearman'));print('normal',r[r.index.str.endswith('-11')].ERBB2.describe())
