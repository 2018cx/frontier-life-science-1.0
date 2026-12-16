import pandas as pd,numpy as np,glob
from scipy.stats import wilcoxon,mannwhitneyu,spearmanr,ttest_1samp
from statsmodels.stats.multitest import multipletests
cat='MMP1 MMP3 MMP13 ADAMTS4 ADAMTS5'.split();cart='COL2A1 ACAN SOX9 COMP COL9A1'.split();imm='PTPRC LST1 TYROBP CD68 FCER1G'.split()
def summarize(x,keys):
 y=x.groupby(keys).agg(n=('umi','size'),ct=('CTSS','sum'),pos=('pos','sum'),umi=('umi','sum'),cat=('cat','mean'));y['rate']=y.pos/y.n;y['CPM']=y.ct*1e6/y.umi;return y
def compare(x,flag):
 y=summarize(x.assign(flag=flag),['id','flag']);y=y[y.n>=5];a=y.CPM.unstack().dropna();b=y.rate.unstack().dropna();p=[]
 for z in [a,b]:
  delta=z[True]-z[False];p.append(wilcoxon(delta).pvalue if len(delta) and delta.abs().sum() else 1);print(len(delta),sum(delta>0),z.median().round(4).values,round(delta.median(),4),round(p[-1],5),end=' | ')
 print();return p
for stage in [True,False]:
 x=pd.read_csv('stage.csv') if stage else pd.concat([pd.read_csv(f) for f in sorted(glob.glob('full/normal?.csv')+glob.glob('full/oa?.csv'))],ignore_index=True)
 x=x[x.Cluster.notna()].copy() if stage else x[(x.ng>=500)&(x.ng<=6500)&(x.mt<.2)].copy();x['pos']=x.CTSS>0;x['cat']=np.log1p(x[cat].div(x.umi,axis=0)*1e4).sum(axis=1);x['cart']=(x[cart]>0).sum(axis=1)>=2;x['imm']=(x[imm]>0).sum(axis=1)>=2
 x['grp']=np.select([x.imm,x.cart],['immune','cart'],'other');print('STAGE?',stage,len(x));print(summarize(x,'grp'));print(summarize(x[x.grp=='cart'],'id'))
 if stage:
  print(summarize(x,'Cluster'));ps=[]
  for k in sorted(x.Cluster.unique()):print(k,end=' ');ps.append(compare(x,x.Cluster==k))
  print('BH',multipletests(np.array(ps).ravel(),method='fdr_bh')[1]);print(summarize(x,'stage'));y=summarize(x,['id','stage']).reset_index();
  for k in ['CPM','rate','cat']:
   s=y.groupby('id').apply(lambda g:spearmanr(g.stage,g[k]).statistic,include_groups=False);print(k,s.values,s.median(),wilcoxon(s))
 else:
  for u in [x,x[x.grp=='cart']]:
   y=summarize(u,'id');print(y)
   for k in ['CPM','rate','cat']:
    a=y[k].iloc[:3];b=y[k].iloc[3:];print(k,a.median(),b.median(),mannwhitneyu(a,b,method='exact'))
  x=x[x.id.str.startswith('oa')].copy()
 for u in [x,x[x.grp=='cart']]:
  u=u.copy();u['depth']=u.groupby('id').umi.transform(lambda a:pd.qcut(a,4,labels=False));rank=u.groupby(['id','depth']).cat.rank(pct=True,method='average');print('high cat',len(u));compare(u,(rank>.75)&(u.cat>0));print('low v high');compare(u[(rank<=.5)|(rank>.75)],rank>.75)
  if stage:print('RegC');compare(u,u.Cluster=='RegC');print('RegC no extreme');v=u[u.CTSS<u.CTSS.quantile(.99)];compare(v,v.Cluster=='RegC')
