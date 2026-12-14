import json
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
D='/app/data/depmap'; R='/app/analysis/results'
seg=pd.read_csv(D+'/OmicsCNSegmentsProfile.csv')
prof=pd.read_csv(D+'/OmicsProfiles.csv')
seg=seg.merge(prof[['ProfileID','ModelID','Datatype']],on='ProfileID',how='left')
seg['length']=(seg.End-seg.Start).clip(lower=1)
seg['abs_log2']=seg.SegmentMean.abs()
seg['breakpoint']=1
def line_metrics(g):
 order=g.sort_values('SegmentMean'); cum=order.length.cumsum()/order.length.sum()
 baseline=float(order.loc[cum>=0.5,'SegmentMean'].iloc[0])
 dev=(g.SegmentMean-baseline).abs()
 return pd.Series({
  'n_segments':len(g),'covered_bp':g.length.sum(),'baseline_log2_CN':baseline,
  'weighted_mean_abs_log2_CN':(g.length*g.abs_log2).sum()/g.length.sum(),
  'weighted_mean_abs_deviation_from_baseline':(g.length*dev).sum()/g.length.sum(),
  'fraction_genome_abs_deviation_gt_0p2':(g.length*(dev>0.2)).sum()/g.length.sum(),
  'fraction_genome_abs_deviation_gt_0p5':(g.length*(dev>0.5)).sum()/g.length.sum(),
  'median_abs_log2_CN':g.abs_log2.median(),'max_abs_log2_CN':g.abs_log2.max(),
 })
metrics=seg.groupby('ModelID').apply(line_metrics,include_groups=False).reset_index()
ge=pd.read_csv(R+'/depmap_selected_gene_effects.csv')
df=ge.merge(metrics,on='ModelID',how='left')
print('models with CN',df.weighted_mean_abs_log2_CN.notna().sum(),'MPM with CN',df.loc[df.is_MPM,'weighted_mean_abs_log2_CN'].notna().sum())
for metric in ['weighted_mean_abs_deviation_from_baseline','fraction_genome_abs_deviation_gt_0p2','n_segments']:
 pair=df[df.is_MPM].dropna(subset=['BUB1',metric])
 sp=stats.spearmanr(pair.BUB1,pair[metric]); pe=stats.pearsonr(pair.BUB1,pair[metric])
 print('MPM',metric,'n',len(pair),'spearman',sp.statistic,'p',sp.pvalue,'pearson',pe.statistic,'p',pe.pvalue)
 pairall=df.dropna(subset=['BUB1',metric])
 spa=stats.spearmanr(pairall.BUB1,pairall[metric]); pea=stats.pearsonr(pairall.BUB1,pairall[metric])
 print('ALL',metric,'n',len(pairall),'spearman',spa.statistic,'p',spa.pvalue,'pearson',pea.statistic,'p',pea.pvalue)
# Compare aneuploidy MPM vs non-MPM.
for metric in ['weighted_mean_abs_deviation_from_baseline','fraction_genome_abs_deviation_gt_0p2','n_segments']:
 a=df.loc[df.is_MPM,metric].dropna(); b=df.loc[~df.is_MPM,metric].dropna()
 mw=stats.mannwhitneyu(a,b,alternative='two-sided')
 print('MPM vs non',metric,'n',len(a),len(b),'medians',np.median(a),np.median(b),'p',mw.pvalue)
# MPM-specific full table
cols=['ModelID','CellLineName','OncotreeCode','BUB1','baseline_log2_CN','weighted_mean_abs_deviation_from_baseline','fraction_genome_abs_deviation_gt_0p2','fraction_genome_abs_deviation_gt_0p5','n_segments','median_abs_log2_CN','max_abs_log2_CN']
print(df.loc[df.is_MPM,cols].to_string(index=False))
summary={}
for metric in ['weighted_mean_abs_deviation_from_baseline','fraction_genome_abs_deviation_gt_0p2','n_segments']:
 pair=df[df.is_MPM].dropna(subset=['BUB1',metric]); sp=stats.spearmanr(pair.BUB1,pair[metric]); pe=stats.pearsonr(pair.BUB1,pair[metric])
 pairall=df.dropna(subset=['BUB1',metric]); spa=stats.spearmanr(pairall.BUB1,pairall[metric]); pea=stats.pearsonr(pairall.BUB1,pairall[metric])
 summary[metric]={'mpm_n':len(pair),'mpm_spearman_rho':float(sp.statistic),'mpm_spearman_p':float(sp.pvalue),'mpm_pearson_r':float(pe.statistic),'mpm_pearson_p':float(pe.pvalue),'all_n':len(pairall),'all_spearman_rho':float(spa.statistic),'all_spearman_p':float(spa.pvalue),'all_pearson_r':float(pea.statistic),'all_pearson_p':float(pea.pvalue)}
metrics.to_csv(R+'/depmap_aneuploidy_metrics.csv',index=False)
df.to_csv(R+'/depmap_gene_effect_with_aneuploidy.csv',index=False)
open(R+'/aneuploidy_summary.json','w').write(json.dumps(summary,indent=2))
