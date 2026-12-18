import csv, gzip, json, re, logging
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import spearmanr, permutation_test, rankdata
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
logging.getLogger('pydeseq2').setLevel(logging.WARNING)
R=Path('/app/data/raw'); O=Path('/app/analysis/tables'); O.mkdir(exist_ok=True)
rows=[]
with gzip.open(R/'GSE157103_series_matrix.txt.gz','rt') as f:
    for line in f:
        if line.startswith('!sample_table_begin'): break
        if line.startswith(('!Sample_title','!Sample_description','!Sample_geo_accession','!Sample_characteristics_ch1')):
            rows.append(next(csv.reader([line],delimiter='\t')))
titles=next(r for r in rows if r[0]=='!Sample_title')[1:]
descriptions=next(r[1:] for r in rows if r[0]=='!Sample_description' and r[1].startswith('C1'))
geo=next(r for r in rows if r[0]=='!Sample_geo_accession')[1:]
meta=pd.DataFrame({'sample_id':descriptions,'title':titles,'geo_accession':geo})
for row in rows:
    if row[0]=='!Sample_characteristics_ch1':
        vals=[re.split(r':\s*',x,maxsplit=1) for x in row[1:]]
        keys={x[0] for x in vals}
        if len(keys)==1 and keys != {''}: meta[keys.pop()]=[x[-1] for x in vals]
meta['case']=meta.title.str.startswith('COVID')
meta['icu_group']=meta.icu.map({'yes':'ICU','no':'NonICU'})
meta['icu']=meta.icu.eq('yes').astype(int)
meta.set_index('sample_id',inplace=True)
meta['severity']=meta.icu.map({1:'ICU',0:'NonICU'})
meta['age']=pd.to_numeric(meta['age (years)'],errors='coerce')
meta['sex']=meta.Sex.str.capitalize()
meta['female']=meta.Sex.eq('female').astype(int)
for name,key in [('ferritin','ferritin (ng/ml)'),('crp','crp (mg/l)')]:
    meta[name+'_value']=pd.to_numeric(meta[key],errors='coerce')
meta=meta.set_index('sample_id')
meta.to_csv(O/'blood_metadata.tsv',sep='\t')
counts=pd.read_csv(R/'GSE157103_genes.ec.tsv.gz',sep='\t',index_col=0).round().clip(lower=0)
tpm=pd.read_csv(R/'GSE157103_genes.tpm.tsv.gz',sep='\t',index_col=0)
print('DESIGN',json.dumps({'samples':len(meta),'counts_match_samples':counts.columns.tolist()==meta.index.tolist(),
      'covid_ICU':int(meta.loc[meta['case'],'icu'].sum()),'covid_nonICU':int((1-meta.loc[meta['case'],'icu']).sum()),'nonCOVID':int((~meta['case']).sum())},indent=2),flush=True)
assert counts.columns.tolist()==meta.index.tolist()==tpm.columns.tolist()
# Count-model: sex/age conversion identical to design below. Observed ICU is ordinary binary.
use=meta['case'] & meta.age.notna() & meta.Sex.notna()
um=meta.loc[use,['icu_group','age','sex']].astype({'age':float})
uc=counts.T.loc[um.index]
keep=uc.sum(axis=0)>=100
scaling=pd.DataFrame({'intercept':1.,'age_10y':um.age/10.,'male':(um.sex=='Male').astype(int),'ICU':(um.icu_group=='ICU').astype(int)})
dds=DeseqDataSet(counts=uc.loc[:,keep],metadata=um,design_factors='icu_group',refit_cooks=False,quiet=True)
dds.obsm['design_matrix']=scaling.rename(columns={'ICU':'icu_group_ICU_vs_NonICU'})
dds.deseq2(); print('DDS_COEFFS',dds.varm['LFC'].columns,flush=True)
st=DeseqStats(dds,contrast=['icu_group','ICU','NonICU'],quiet=True)
st.contrast=['ICU','1','0']; st.run_wald_test(); st._cooks_filtering(); st._p_value_adjustment(); st.contrast=['ICU','1','0']; st.summary()
print('ACTIVE_CONTRAST',st.contrast_vector.tolist(),flush=True)
de=st.results_df.rename(columns={'log2FoldChange':'ICU_log2FC','lfcSE':'se','pvalue':'p_unadjusted','padj':'q_all_expressed'})
de.to_csv(O/'blood_deseq2_all_genes.tsv',sep='\t')
print('DESEQ2 KEY n='+str(len(um))+'\n',de.loc[[g for g in ['PARP1','PARP14','PARP10','PARP9','IL6','TNF','CASP3','BAX','FAS'] if g in de.index]].to_string(),flush=True)
# logTPM sets are un-centred means of log gene TPM; separate z set is used for predictive association.
lp=np.log2(tpm+0.1)
GENE_SETS={
'PAR_turnover':['PARP1','PARP2','PARP3','PARG','NUDT16'],
'inflammation':['IL6','TNF','IL1B','CXCL8','CCL2','CCL3','CXCL10','NFKB1','RELA'],
'innate':['IFNB1','IFNL1','IRF3','IRF7','STAT1','STAT2','ISG15','MX1','OAS1','IFIH1','DDX58'],
'cell_death':['CASP3','CASP7','FAS','FADD','BAX','BAK1','MLKL','RIPK1','RIPK3'],
'autophagy_hypothesis':['ATG5','ATG7','BECN1','MAP1LC3B'],
'DNA_repair':['XRCC1','APEX1','LIG3','POLB','XPC']}
for name,genes in GENE_SETS.items():
    use_genes=[g for g in genes if g in lp.index]
    meta[name]=lp.loc[use_genes].mean()
    meta[name+'_z']=((lp.loc[use_genes].T-lp.loc[use_genes].mean(axis=1))/lp.loc[use_genes].std(axis=1)).mean(axis=1)
meta['PARP1_log2TPM']=lp.loc['PARP1'];meta['PARP14_log2TPM']=lp.loc['PARP14']
meta['PARP1_z']=(lp.loc['PARP1']-lp.loc['PARP1'].mean())/lp.loc['PARP1'].std()
meta['PARP14_z']=(lp.loc['PARP14']-lp.loc['PARP14'].mean())/lp.loc['PARP14'].std()
meta.to_csv(O/'blood_sample_scores.tsv',sep='\t')
# Population severity model across controls/cases (standardized full cohort).
rows=[]
for score in ['PAR_turnover','inflammation','innate','cell_death','autophagy_hypothesis','DNA_repair','PARP1_z','PARP14_z']:
    d=meta[[score,'icu','age','female']].astype(float).dropna()
    fit=sm.Logit(d.icu,sm.add_constant(d[[score,'age','female']])).fit(disp=False)
    ols=sm.OLS(d[score],sm.add_constant(d[['icu','age','female']])).fit(cov_type='HC3')
    rows.append({'score':score,'n_ICU':int(d.icu.sum()),'n_nonICU':int((1-d.icu).sum()),'OR_per_SD':np.exp(fit.params[score]),
        'logit_p':fit.pvalues[score],'adj_difference_in_units':ols.params.icu,'adj_HC3_se':ols.bse.icu,'adj_OLS_p':ols.pvalues.icu})
sc=pd.DataFrame(rows).set_index('score')
sc['q_across_scores']=multipletests(sc.logit_p,method='fdr_bh')[1]
sc.to_csv(O/'blood_score_severity_models.tsv',sep='\t')
print('ALL SEVERITY CONTROLS + CASES\n',sc.to_string(),flush=True)
# Case-only core model. Inflammation vs PARP1 conditional on severity. Permutation tests exact label null.
core=[]
for score in ['PAR_turnover','inflammation','innate','cell_death','autophagy_hypothesis','DNA_repair','PARP1_log2TPM','PARP14_log2TPM']:
    d=meta.loc[meta['case'],[score,'icu','age','female']].astype(float).dropna()
    ols=sm.OLS(d[score],sm.add_constant(d[['icu','age','female']])).fit(cov_type='HC3')
    logit=sm.Logit(d.icu,sm.add_constant(d[[score,'age','female']])).fit(disp=False)
    obs_rank=rankdata(d[score]-sm.OLS(d[score],sm.add_constant(d[['age','female']])).fit().resid+d[score])
    core.append({'score':score,'case_ICU':int(d.icu.sum()),'case_nonICU':int((1-d.icu).sum()),
        'mean_nonICU':d.loc[d.icu==0,score].mean(),'mean_ICU':d.loc[d.icu==1,score].mean(),
        'adj_difference':ols.params.icu,'adj_se':ols.bse.icu,'adj_p':ols.pvalues.icu,
        'OR_raw_per_unit':np.exp(logit.params[score]),'OR_per_observed_SD':np.exp(logit.params[score]*d[score].std()),
        'logit_p':logit.pvalues[score]})
ct=pd.DataFrame(core).set_index('score');ct['q_adj_across_score']=multipletests(ct.adj_p,method='fdr_bh')[1]
ct.to_csv(O/'blood_case_severity_models.tsv',sep='\t')
print('CASE-ONLY SEVERITY\n',ct.to_string(),flush=True)
ass=[]
for gene in ['PARP1_log2TPM','PARP14_log2TPM','PAR_turnover']:
    for label,y in [('inflammation','inflammation'),('innate','innate'),('cell_death','cell_death')]:
        d=meta.loc[meta['case'],[gene,y,'icu','age','female']].dropna().astype(float)
        fit=sm.OLS(d[y],sm.add_constant(d[[gene,'icu','age','female']])).fit(cov_type='HC3')
        total=spearmanr(d[gene],d[y])
        ass.append({'target_expr':gene,'pathway_score':y,'n':len(d),'marginal_rho':total.statistic,'marginal_p':total.pvalue,
          'conditional_coef':fit.params[gene],'conditional_HC3_se':fit.bse[gene],'conditional_p':fit.pvalues[gene]})
assoc=pd.DataFrame(ass);assoc.to_csv(O/'blood_pathway_associations.tsv',sep='\t',index=False)
print('CONDITIONAL PATHWAY\n',assoc.to_string(index=False),flush=True)
labs=[]
for lab in ['crp_value','ferritin_value']:
    for gene in ['PARP1_log2TPM','PARP14_log2TPM']:
        d=meta.loc[meta['case'],[gene,lab,'icu','age','female']].dropna().astype(float)
        co=spearmanr(d[gene],d[lab])
        fit=sm.OLS(d[lab],sm.add_constant(d[[gene,'icu','age','female']])).fit(cov_type='HC3')
        labs.append({'lab':lab,'gene':gene,'n':len(d),'rho':co.statistic,'spearman_p':co.pvalue,'lab_per_logTPM_coef_ICU_adjusted':fit.params[gene],'conditional_p':fit.pvalues[gene]})
labt=pd.DataFrame(labs);labt.to_csv(O/'blood_lab_associations.tsv',sep='\t',index=False)
print('LAB ASSOCIATIONS\n',labt.to_string(index=False),flush=True)
print('FDR_sig_genes',int((de.q_all_expressed<.05).sum()),'of',len(de),flush=True)
