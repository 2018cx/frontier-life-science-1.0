import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.contingency_tables import Table2x2
import statsmodels.api as sm
r=pd.read_csv('gdc_brca_rna_selected.tsv',sep='\t')
r['tpm']=pd.to_numeric(r['tpm_unstranded'],errors='coerce')
r['log2_tpm1']=np.log2(r['tpm']+1)
e=r[r.gene_name=='ERBB2'].copy()
# collapse technical/aliquot files to one value per case (mean log2 TPM)
e=e.groupby(['case_id','submitter_id'],as_index=False).agg(log2_tpm1=('log2_tpm1','mean'),tpm=('tpm','mean'),n_rna_files=('file_id','nunique'))
cn=pd.read_csv('gdc_brca_cnv_erbb2_segments.tsv',sep='\t')
cn['weighted']=cn.overlap_bp*cn.segment_mean
a=cn.groupby(['case_id','submitter_id'],as_index=False).agg(weighted=('weighted','sum'),overlap=('overlap_bp','sum'),nseg=('segment_mean','size'),max_seg=('segment_mean','max'),n_cnv_files=('file_id','nunique'))
a['erbb2_seg_mean']=a.weighted/a.overlap
d=e.merge(a,on=['case_id','submitter_id'],how='inner')
print('merged case-level',len(d),'RNA cases',len(e),'CN cases',len(a),'duplicate RNA cases',int((e.n_rna_files>1).sum()),'duplicate CN cases',int((a.n_cnv_files>1).sum()))
print('CN summary',d.erbb2_seg_mean.describe().to_string())
print('expr summary',d.log2_tpm1.describe().to_string())
for x,y in [('erbb2_seg_mean','log2_tpm1'),('erbb2_seg_mean','tpm')]:
 print('spearman',x,y,stats.spearmanr(d[x],d[y],nan_policy='omit'))
 print('pearson',x,y,stats.pearsonr(d[x],d[y]))
for th in [0.5,1.0,1.5,2.0]:
 g=d.erbb2_seg_mean>=th
 print('\nthreshold',th,'n',int(g.sum()),'fraction',float(g.mean()))
 for col in ['log2_tpm1','tpm']:
  x=d.loc[g,col]; y=d.loc[~g,col]
  print(col,'high median',float(x.median()),'low median',float(y.median()),'MWU',stats.mannwhitneyu(x,y,alternative='two-sided'))
 q=d.log2_tpm1>=d.log2_tpm1.quantile(.75)
 tab=pd.crosstab(g,q)
 print('top quartile table',tab.to_dict())
 t=Table2x2(tab.values); print('OR',float(t.oddsratio),'p',float(t.log_oddsratio_pvalue()))
X=sm.add_constant(d.erbb2_seg_mean); fit=sm.OLS(d.log2_tpm1,X).fit(); print('\nOLS coef',fit.params.to_dict(),'R2',float(fit.rsquared),'p',float(fit.pvalues['erbb2_seg_mean']))
for th in [0.5,1.0,1.5,2.0]: d[f'amp_{th}']=d.erbb2_seg_mean>=th
d.to_csv('tcga_brca_erbb2_case_level.tsv',sep='\t',index=False)
