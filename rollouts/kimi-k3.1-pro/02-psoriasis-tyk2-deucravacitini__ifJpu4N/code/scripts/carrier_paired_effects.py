from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import ttest_1samp,wilcoxon
R=Path('/app/data/raw/geo');O=Path('/app/analysis/tables')
norm=pd.read_csv(R/'GSE216458_IL23R_normalized_count_matrix.csv.gz',index_col=0)
m=pd.read_csv(O/'GSE216458_verified_design.csv',index_col=0)
responses={}
for sub in m.subject.unique():
 base=m.index[(m.subject==sub)&(m.condition=='unstim')].item()
 for cond in ['IL23','IL1b_IL23','IL12','IL1b']:
  stim=m.index[(m.subject==sub)&(m.condition==cond)].item()
  responses[(sub,cond)]=(norm[stim]-norm[base]).to_numpy()
R0=pd.DataFrame(responses,index=norm.index)
R0.to_csv(O/'GSE216458_paired_expression_responses_correct.csv')
genes=['SOCS3','STAT3','STAT4','IL22','CCL20','IFNG','MX1','OAS1','LY6E','TYK2']
for cond in ['IL23','IL1b_IL23','IL12','IL1b']:
 ctl=pd.concat([(sub,cond) for sub in ['HC1','HC2','HC3','HC4','HC5','HC6','HC8','HC9','HC10']])
 a=pd.concat([('TYK2_P1104A_1',cond),('TYK2_P1104A_2',cond)])
 ko=pd.concat([('TYK2',cond)])
 r381=pd.concat([('IL23R_R381Q_1',cond),('IL23R_R381Q_2',cond)])
 print('\nCONDITION',cond,'SOCS3')
 print('carrier',a.to_dict(),'WTdistribution',R0[ctl].describe().round(3).to_dict(),'KO',ko.to_dict(),'R381Q',r381.to_dict())
 print('carrier minus WTmean');print(np.abs(R0[a]-R0[ctl].mean(axis=1)).sort_values().tail(0).to_string())
 high=R0[ctl].quantile(1/20,axis=1) if False else None
 # Two carriers both below ninth lowest healthy value for uniform percentile among 22 possible positions; exact sign probability under exchangeability (1/11)^2=1/121 (two-sided two-tailed both tails=0.01653). Describe only not independent LDA test
 ct=R0[['TYK2_P1104A_1_IL23','TYK2_P1104A_2_IL23',(*('HC1',cond),*)]] if False else None
 # define independent full rank gene response across carrier+healthy: permutation exact group extremeness statistic selected genes exploratory
 for gene in genes:
  all=R0[[a[1],*ctl]] if False else R0.loc[gene,[*a,*ctl]]
 if cond=='IL23':
  v=R0[[*ctl,*a]].T
  print('Whole IL23 healthy and carrier')
  print(v.loc[[a[0],a[1]],:].describe(percentiles=[.05,.25,.5,.75,.95]).round(3).to_string())
  print('Carrier separate values fraction below healthy min/count both')
  counts={}
  for gene in v.columns:
   wtvals=v[[*ctl]][gene].values
   cs=v[[*a]][gene].values
   counts[gene]=dict(carrier_min=cs.min(),carrier_max=cs.max(),wt_min=wtvals.min(),wt_median=np.median(wtvals),wt_max=wtvals.max(),both_below=bool(np.max(cs)<np.min(wtvals)),both_above=bool(np.min(cs)>np.max(wtvals)))
  out=pd.DataFrame.from_dict(counts,orient='index')
  out['delta']=v[[*a]].mean()-v[[*ctl]].mean()
  out.to_csv(O/'GSE216458_IL23_extremal_response_check.csv')
  print(out.sort_values('delta').head(20).round(3).to_string());print('top positive');print(out.sort_values('delta').tail(10).round(3).to_string())
  print(out.loc[[g for g in genes if g in out.index]].round(3).to_string())
  for genotype,cols in [('knockout',[('TYK2',cond)]),('R381Q',[('IL23R_R381Q_1',cond),('IL23R_R381Q_2',cond)])]:
   a1=R0[cols].mean(axis=1)-R0[ctl].mean(axis=1)
   print(genotype,a1[a1.abs().nlargest(5).index].round(3).to_dict(),'SOCS3',a1.SOCS3,'IFNG',a1.IFNG)
 # healthy response positivity SOCS3 validates pathway response across all donors
 t=ttest_1samp(R0[ctl],0,axis=1)
 print('SOCS3 healthy mean',R0.loc['SOCS3',ctl].mean(),'ttest versus 0 p healthy',t.pvalue[v.columns.get_loc('SOCS3')] if False else ttest_1samp(R0.loc['SOCS3',ctl],0))
