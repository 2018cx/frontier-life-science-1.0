import pandas as pd,numpy as np,gzip,re,statsmodels.formula.api as sm
from scipy.stats import spearmanr,wilcoxon,ttest_1samp
cat='MMP1 MMP3 MMP13 ADAMTS4 ADAMTS5'.split();imm='PTPRC LST1 TYROBP CD68 FCER1G'.split();genes=['CTSS','ACAN','COL2A1']+cat+imm
def score(x,gs):
 a=x[x.columns.intersection(gs)];return ((a-a.mean())/a.std()).mean(axis=1)
def bulk():
 a=pd.concat([x.groupby('symbol').sum() for x in pd.read_excel('webGSE114007_raw_counts.xlsx',sheet_name=None).values()],axis=1).dropna();print(a.shape,a.loc['CTSS'].values)
 b=a[(a>0).all(axis=1)];sf=np.exp(np.log(b).sub(np.log(b).mean(axis=1),axis=0).median());x=np.log2(a.loc[genes]/sf+.5).T
 for l in gzip.open('114soft.gz','rt'):
  if l.startswith('!Sample_title'):k=l.strip().split(' = ')[1];assert k in x.index
  if l.startswith('!Sample_characteristics_ch1'):
   t,v=l.strip().split(' = ')[1].split(': ');x.loc[k,t.lower()]=v
  if l.startswith('!Sample_platform_id'):x.loc[k,'plat']=l.strip().split(' = ')[1]
 x['age']=x.age.astype(float);x['oa']=x.index.str.startswith('OA').astype(int);x['immune']=score(x,imm);x['cat']=score(x,cat);print(x.groupby(['oa','plat']).agg({'age':['size','min','mean','max'],'CTSS':'mean'}));print(x.sex.unique());x.to_csv('bulk.csv')
 for f in ['oa','oa+C(plat)+age+C(sex)','oa+C(plat)+age+C(sex)+immune','cat+oa+C(plat)+age+C(sex)','cat+oa+C(plat)+age+C(sex)+immune']:
  m=sm.ols('CTSS~'+f,x).fit(cov_type='HC3',use_t=True);k=f.split('+')[0];print(f,m.nobs,m.params[k],m.conf_int().loc[k].values,m.pvalues[k]);
 for g in ['immune','cat']+cat:print('OA only',g,spearmanr(x[x.oa==1].CTSS,x[x.oa==1][g]))
def paired(i,anno):
 a=pd.read_csv(anno,sep='\t',comment='#',skiprows=next(j for j,l in enumerate(gzip.open(anno,'rt')) if l.startswith('ID\t')),usecols=[0,2],index_col=0,dtype=str);a=a[a.iloc[:,0].isin(genes)];print(i,a.iloc[:,0].value_counts().to_dict());f=str(i)+'series.gz';title=next(l for l in gzip.open(f,'rt') if l.startswith('!Sample_title')).strip().replace('"','').split('\t')[1:];b=pd.read_csv(f,sep='\t',comment='!',index_col=0);b.index=b.index.astype(str);b.columns=title;z=b.join(a,how='inner').set_index('Gene symbol');print(z.loc[['CTSS']].iloc[:,:4]);x=z.groupby(level=0).mean().T
 if i==57218:ix=[s.split('_')[2:] for s in title]
 else:ix=[[s.split()[-1],s.split()[0]] for s in title]
 x.index=pd.MultiIndex.from_tuples(list(map(tuple,ix)));x['cat']=score(x,cat);x['immune']=score(x,imm);d=(x.xs('OA' if i==57218 else 'Damaged',level=1)-x.xs('Preserved' if i==57218 else 'Healthy',level=1)).dropna(subset=['CTSS']);d.to_csv(str(i)+'diff.csv');y=d.CTSS;print('pairs',len(y),sum(y>0),y.mean(),ttest_1samp(y,0).confidence_interval(),wilcoxon(y));print(d.corr('spearman').CTSS);print('cat',spearmanr(y,d.cat));
if __name__=='__main__':bulk();paired(57218,'gpl.gz')
