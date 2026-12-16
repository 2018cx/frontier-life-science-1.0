from pathlib import Path
import pandas as pd,numpy as np
from scipy import stats
r=Path('/app/analysis/evidence'); t=Path('/app/analysis/tables'); m=pd.read_csv(r/'GSE255460_metadata.csv.gz').set_index('X'); c=pd.read_csv(t/'GSE255460_prefix_selected_counts.tsv.gz',sep='\t',index_col=0); assert set(m.index)==set(c.index);m=m.join(c); m['donor']=np.where(m.trait=='Control',m.ID,m['sample']); m['n']=1; m['chondro']=m[['COL9A2','COL11A1','PRG4']].gt(0).any(axis=1); m['immune']=m[['PTPRC','FCER1G','C1QA','C1QB']].gt(0).any(axis=1)
a=m.loc[m.trait.eq('OA')].copy(); print('OA CTSS+ marker co-detection by annotation');print(a[a.CTSS>0].groupby('celltype')[['chondro','immune','n']].sum().to_string());
keys=['donor','trait','celltype']; agg=['CTSS','nCount_RNA','ADAMTS4','PTPRC','FCER1G','C1QA','C1QB','COL9A2','COL11A1','PRG4','n']; out=[]
for label,x in [('all',m),('exclude InfC',m[m.celltype.ne('InfC')]),('marker-filtered',m[m.chondro & ~m.immune])]:
 y=x.groupby(keys)[agg].sum().reset_index(); v=x.groupby(['donor','trait'])[agg].sum(); v['ctss']=np.log2(1+1e6*v.CTSS/v.nCount_RNA); va=v.xs('OA',level='trait').ctss; vc=v.xs('Control',level='trait').ctss; q=stats.ttest_ind(va,vc,equal_var=False); print(label,'cells',len(x),'OA minus Control all states combined',va.mean()-vc.mean(),q.confidence_interval(),q.pvalue)
 u=y[(y.n>=10)&y.trait.eq('OA')].copy();
 for k in agg:
  if k not in ['nCount_RNA','n']:u[k]=np.log2(1+1e6*u[k]/u.nCount_RNA)
 if label=='all':print('OA state donor median selected marker logCPMs');print(u.groupby('celltype')[['CTSS','ADAMTS4','PTPRC','FCER1G','C1QA','C1QB','COL9A2','COL11A1','PRG4']].median().round(2).to_string());
 p=u.pivot(index='donor',columns='celltype',values='CTSS');
 for state in ('FC','preHTC','HTC','InfC'):
  if state not in p:continue
  e=(p[state]-p.HomC).dropna();q=stats.ttest_1samp(e,0);
  print(label,state,len(e),'diff',e.mean(),q.confidence_interval(),q.pvalue)
  out.append(dict(filter=label,state=state,n=len(e),diff=e.mean(),lo=q.confidence_interval().low,hi=q.confidence_interval().high,p=q.pvalue))
pd.DataFrame(out).to_csv(t/'GSE255460_marker_sensitivity.tsv',sep='\t',index=False)
