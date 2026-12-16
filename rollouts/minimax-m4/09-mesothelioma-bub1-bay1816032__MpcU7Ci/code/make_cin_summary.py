import pandas as pd
from scipy import stats
m=pd.read_csv('/app/analysis/tcga_meso_bub1_aneuploidy.csv'); seg=pd.read_csv('/app/analysis/tcga_meso_segment_metrics_file.csv'); expr=pd.read_csv('/app/analysis/tcga_meso_expression.csv'); wide=expr.pivot(index='case',columns='gene',values='log2_tpm1').reset_index(); seg['rep']=seg.groupby('case').cumcount()
rows=[]
for metric in ['weighted_abs','frac_abs_ge_0_2','n_abs_ge_0_2','n_segments']:
 d=m[['case','BUB1',metric]].dropna(); pr=stats.pearsonr(d.BUB1,d[metric]); sr=stats.spearmanr(d.BUB1,d[metric]); rows.append(dict(metric=metric,analysis='case-averaged',n=len(d),pearson_r=pr[0],pearson_p=pr[1],spearman_rho=sr[0],spearman_p=sr[1]))
 for rep in [0,1]:
  d=seg[seg.rep==rep].merge(wide[['case','BUB1']],on='case'); pr=stats.pearsonr(d.BUB1,d[metric]); sr=stats.spearmanr(d.BUB1,d[metric]); rows.append(dict(metric=metric,analysis=f'file replicate {rep}',n=len(d),pearson_r=pr[0],pearson_p=pr[1],spearman_rho=sr[0],spearman_p=sr[1]))
out=pd.DataFrame(rows); out.to_csv('/app/analysis/tcga_cin_summary.csv',index=False); print(out.to_string(index=False))
