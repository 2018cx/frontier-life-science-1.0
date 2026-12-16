import pandas as pd,numpy as np
from scipy import stats
import statsmodels.api as sm
m=pd.read_csv('/app/analysis/tcga_meso_bub1_aneuploidy.csv')
# proliferation score mean log2 TPM of genes
genes=['MKI67','PCNA','CCNB1','CCNA2','CDK1','CDK2','AURKA','PLK1','CDC20']
# columns may not all present in merged; inspect
print([g for g in genes if g in m.columns])
m['prolif_score']=m[[g for g in genes if g in m.columns]].mean(axis=1)
for metric in ['weighted_abs','frac_abs_ge_0_2','n_abs_ge_0_2','n_segments']:
 for gene in ['BUB1','BUB1B']:
  d=m[['case',gene,metric,'prolif_score']].dropna()
  X=sm.add_constant(d[['prolif_score']]); y=d[gene]
  res=sm.OLS(y,X).fit(); resid_gene=res.resid
  res2=sm.OLS(d[metric],X).fit(); resid_metric=res2.resid
  pr=stats.pearsonr(resid_gene,resid_metric); sr=stats.spearmanr(resid_gene,resid_metric)
  # regression metric ~ gene + prolif
  X2=sm.add_constant(d[[gene,'prolif_score']]); fit=sm.OLS(d[metric],X2).fit()
  print(metric,gene,'partial pearson r %.3f p %.3g'%pr[:2],'partial spearman %.3f p %.3g'%sr[:2],'OLS beta gene %.4f p %.3g'% (fit.params[gene],fit.pvalues[gene]))
# correlation BUB1 with proliferation
print('BUB1 vs prolif',stats.pearsonr(m.BUB1,m.prolif_score),stats.spearmanr(m.BUB1,m.prolif_score))
