import pandas as pd,statsmodels.formula.api as smf
pb=pd.read_csv('/app/analysis/results/GSE104782_donor_stage_pseudobulk.tsv',sep='\t')
rows=[]
for outcome in ['catabolic_score','ecm_score']:
 for formula in [f'{outcome} ~ CTSS_mean_log1p + C(donor)',f'{outcome} ~ CTSS_mean_log1p + stage + C(donor)']:
  fit=smf.ols(formula,data=pb).fit(cov_type='HC3')
  rows.append({'outcome':outcome,'formula':formula,'CTSS_coef':fit.params['CTSS_mean_log1p'],'se':fit.bse['CTSS_mean_log1p'],'p':fit.pvalues['CTSS_mean_log1p'],'stage_coef':fit.params.get('stage'),'stage_p':fit.pvalues.get('stage'),'r2':fit.rsquared})
print(pd.DataFrame(rows).to_string(index=False))
pd.DataFrame(rows).to_csv('/app/analysis/results/GSE104782_ctss_catabolic_models.tsv',sep='\t',index=False)
