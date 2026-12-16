import pandas as pd,numpy as np
from scipy import stats as s
m=pd.read_csv('meta.gz',index_col=0);b=pd.read_csv('barcodes.gz',header=None)[0];genes=pd.read_csv('genes.gz',header=None)[0];x=pd.read_csv('sparse',sep=' ',header=None);x=x.pivot(index=1,columns=0,values=2).fillna(0);x.index=b.values[x.index-1];x.columns=genes.values[x.columns-1];m=m.join(x);m[x.columns]=m[x.columns].fillna(0);m=m[m.Diagnosis.isin(['Control','IPF'])].copy();m['cells']=1;m['positive']=(m.TNIK>0).astype(int);m['myo']=m.celltype=='Myofibroblasts';d=m[m.celltype.str.contains('ibroblast')];print('cells',d.groupby(['Diagnosis','celltype']).agg({'cells':'sum','positive':'sum','TNIK':'sum','Sample_Name':'nunique'}))
def pb(d,ks):
 z=d.groupby(ks)[['nCount_RNA','cells','positive']+list(x.columns)].sum();z['log']=np.log2((z.TNIK+.5)/(z.nCount_RNA+1)*1e6);z['cpm']=z.TNIK/z.nCount_RNA*1e6;z['activation']=np.log2((z[['COL1A1','ACTA2','POSTN','COL3A1','FN1']]+.5).div(z.nCount_RNA+1,axis=0)*1e6).mean(axis=1);return z
z=pb(d,['Diagnosis','Sample_Name']);z.to_csv('sc.csv');print(z[['cells','TNIK','nCount_RNA','cpm']]);
for cut in [1,10,20]:
 w=z[z.cells>=cut];print(cut,w.groupby(level=0)[['cpm','activation']].median(),w.groupby(level=0).size());print('MW',s.mannwhitneyu(w.loc['IPF'].cpm,w.loc['Control'].cpm));print('rho IPF',s.spearmanr(w.loc['IPF'].cpm,w.loc['IPF'].activation))
y=pb(d,['Diagnosis','Sample_Name','myo']);y.to_csv('states.csv');
for cut in [1,5,10]:
 for k in ['cpm','activation']:
  w=y[y.cells>=cut][k].unstack().dropna();print('paired',cut,k,len(w),w.median().to_dict(),s.wilcoxon(w[True],w[False]) if len(w)>1 else '')
