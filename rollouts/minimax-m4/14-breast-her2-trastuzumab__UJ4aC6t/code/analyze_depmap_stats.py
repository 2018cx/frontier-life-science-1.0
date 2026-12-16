import pandas as pd,numpy as np,csv,json
from scipy import stats
from statsmodels.stats.contingency_tables import Table2x2
base='/app/analysis/geo'
m=pd.read_csv(base+'/model_23q2.csv',low_memory=False)
cr=pd.read_csv(base+'/crispr_gene_effect_23q2.csv',usecols=['ModelID','ERBB2 (2064)']).rename(columns={'ERBB2 (2064)':'effect'})
dep=pd.read_csv(base+'/crispr_gene_dependency_23q2.csv',usecols=['ModelID','ERBB2 (2064)']).rename(columns={'ERBB2 (2064)':'dependency'})
cn=pd.read_csv(base+'/omics_cn_gene_23q2.csv',usecols=['Unnamed: 0','ERBB2 (2064)']).rename(columns={'Unnamed: 0':'ModelID','ERBB2 (2064)':'cn_log2'})
ex=pd.read_csv(base+'/omics_expr_tpm_23q2.csv',usecols=['Unnamed: 0','ERBB2 (2064)']).rename(columns={'Unnamed: 0':'ModelID','ERBB2 (2064)':'expr_log2_tpm'})
d=m.merge(cr,on='ModelID',how='left').merge(dep,on='ModelID',how='left').merge(cn,on='ModelID',how='left').merge(ex,on='ModelID',how='left')
d['breast']=d.OncotreeLineage.eq('Breast')
# complete cases for main analysis
b=d[d.breast & d.effect.notna() & d.cn_log2.notna() & d.expr_log2_tpm.notna()].copy()
print('BREAST complete n',len(b),'models',b.ModelID.nunique())
for c in ['cn_log2','expr_log2_tpm','effect','dependency']:
 print(c,b[c].describe(percentiles=[.1,.25,.5,.75,.9,.95]).to_string())
for x in ['cn_log2','expr_log2_tpm']:
 print('spearman',x,'effect',stats.spearmanr(b[x],b.effect,nan_policy='omit'))
 print('spearman',x,'dependency',stats.spearmanr(b[x],b.dependency,nan_policy='omit'))
# thresholds
for th in [1.0,1.5,2.0,2.5]:
 g=b.cn_log2>=th
 print('\nCN threshold',th,'n high',int(g.sum()),'n low',int((~g).sum()))
 for c in ['effect','dependency']:
  x=b.loc[g,c]; y=b.loc[~g,c]
  print(c,'high median',float(x.median()),'low median',float(y.median()),'MWU',stats.mannwhitneyu(x,y,alternative='two-sided'))
 for pcut in [0.5,0.9]:
  tab=pd.crosstab(g,b.dependency>=pcut)
  t=Table2x2(tab.values); print('dependency>=',pcut,'table',tab.to_dict(),'OR',float(t.oddsratio),'p',float(t.log_oddsratio_pvalue()))
# expression top quartile / thresholds
for q in [.75,.9]:
 g=b.expr_log2_tpm>=b.expr_log2_tpm.quantile(q)
 print('\nEXPR quantile',q,'n high',int(g.sum()))
 for c in ['effect','dependency']:
  x=b.loc[g,c]; y=b.loc[~g,c]; print(c,'high median',float(x.median()),'low median',float(y.median()),'MWU',stats.mannwhitneyu(x,y,alternative='two-sided'))
# joint high CN and expression
for cth in [1.5,2.0]:
 for eq in [.75,.9]:
  g=(b.cn_log2>=cth)&(b.expr_log2_tpm>=b.expr_log2_tpm.quantile(eq))
  print('\njoint CN',cth,'exprq',eq,'n',int(g.sum()))
  for c in ['effect','dependency']:
   x=b.loc[g,c]; y=b.loc[~g,c]; print(c,'high med',float(x.median()),'other med',float(y.median()),'MWU',stats.mannwhitneyu(x,y,alternative='two-sided'))
# all-line specificity: breast high CN vs non-breast
allc=d[d.effect.notna() & d.cn_log2.notna() & d.expr_log2_tpm.notna()].copy()
for th in [1.5,2.0]:
 g=(allc.breast)&(allc.cn_log2>=th); nb=(~allc.breast)
 print('\nSPECIFICITY CN',th,'breast high n',int(g.sum()),'nonbreast n',int(nb.sum()))
 for c in ['effect','dependency']:
  x=allc.loc[g,c]; y=allc.loc[nb,c]; print(c,'breast-high med',float(x.median()),'nonbreast med',float(y.median()),'MWU',stats.mannwhitneyu(x,y,alternative='two-sided'))
# save
b.to_csv('depmap_breast_erbb2_complete.tsv',sep='\t',index=False)
allc.to_csv('depmap_all_erbb2_complete.tsv',sep='\t',index=False)
