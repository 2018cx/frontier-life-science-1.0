import glob,numpy as np,pandas as pd
from scipy.stats import hypergeom,wilcoxon,mannwhitneyu
exec(open('sc.py').read().split('for stage in')[0]);print('fixed depth 2000 UMI')
for stage in [True,False]:
 x=pd.read_csv('stage.csv') if stage else pd.concat([pd.read_csv(f) for f in sorted(glob.glob('full/*.csv'))],ignore_index=True);print('starting',len(x));x=x[x.Cluster.notna()] if stage else x[(x.ng>=500)&(x.ng<=6500)&(x.mt<.2)];x=x[(x.umi>=2000)&((x[cart]>0).sum(axis=1)>=2)&((x[imm]>0).sum(axis=1)<2)].copy();x['pos']=x.CTSS>0;x['cat']=np.log1p(x[cat].div(x.umi,axis=0)*1e4).sum(axis=1);x['rate2000']=hypergeom.sf(0,x.umi.astype(int),x.CTSS,2000);q=x.groupby('id').rate2000.mean();print('n',len(x),q)
 if not stage:print('OA case control',mannwhitneyu(q.iloc[:3],q.iloc[3:],method='exact'));x=x[x.id.str.startswith('oa')].copy()
 x['depth']=x.groupby('id').umi.transform(lambda a:pd.qcut(a,4,labels=False));rank=x.groupby(['id','depth']).cat.rank(pct=True,method='average');x['high']=(rank>.75)&(x.cat>0);print('RARE',x.groupby(['id','high']).rate2000.mean().unstack());
 for k in ['CTSS','CTSB','CTSK','CTSD','RPLP0','GAPDH']:
  a=x.groupby(['id','high'])[[k,'umi']].sum();u=(a[k]/a.umi*1e6).unstack();print(k,(u[True]>u[False]).sum(),np.round(u.median().values,3),wilcoxon(u[True]-u[False]).pvalue)
 print('strict none immune');v=x[(x[imm]>0).sum(axis=1)==0];compare(v,v.high)
