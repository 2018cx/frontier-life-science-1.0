import pandas as pd,statsmodels.formula.api as smf
pb=pd.read_csv('/app/analysis/results/GSE104782_donor_stage_pseudobulk.tsv',sep='\t')
rows=[]
for outcome in ['CTSS_mean_log1p','CTSS_detect','catabolic_score','ecm_score']:
 for formula in [f'{outcome} ~ stage + C(donor)',f'{outcome} ~ stage + n_genes + C(donor)']:
  f=smf.ols(formula,data=pb).fit(cov_type='HC3'); rows.append({'outcome':outcome,'formula':formula,'stage_coef':f.params['stage'],'stage_p':f.pvalues['stage'],'n_genes_coef':f.params.get('n_genes'),'n_genes_p':f.pvalues.get('n_genes')})
print(pd.DataFrame(rows).to_string(index=False)); pd.DataFrame(rows).to_csv('/app/analysis/results/GSE104782_quality_adjusted_models.tsv',sep='\t',index=False)
