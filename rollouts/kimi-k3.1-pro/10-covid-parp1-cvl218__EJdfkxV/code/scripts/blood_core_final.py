import csv, gzip, re, json, logging
from pathlib import Path
import numpy as np,pandas as pd
import statsmodels.api as sm
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
logging.getLogger('pydeseq2').setLevel(logging.WARNING)
R=Path('/app/data/raw');O=Path('/app/analysis/tables')
rows=[]
with gzip.open(R/'GSE157103_series_matrix.txt.gz','rt') as f:
 for line in f:
  if line.startswith('!sample_table_begin'):break
  if line.startswith(('!Sample_title','!Sample_description','!Sample_geo_accession','!Sample_characteristics_ch1')):
   rows.append(next(csv.reader([line],delimiter='\t')))
titles=next(r[1:] for r in rows if r[0]=='!Sample_title')
desc=next(r[1:] for r in rows if r[0]=='!Sample_description' and r[1]=='C1')
meta=pd.DataFrame({'sample_id':desc,'title':titles,'geo':next(r[1:] for r in rows if r[0]=='!Sample_geo_accession')})
for row in rows:
 if row[0]=='!Sample_characteristics_ch1':
  vals=[re.split(r':\s*',x,maxsplit=1) for x in row[1:]]
  keys={x[0] for x in vals}
  if len(keys)==1 and keys != {''}:meta[keys.pop()]=[x[-1] for x in vals]
meta['case']=meta.title.str.startswith('COVID')
meta['icu_group']=meta.icu.map({'yes':'ICU','no':'NonICU'})
meta['icu']=meta.icu.eq('yes').astype(int)
meta['age']=pd.to_numeric(meta['age (years)'],errors='coerce')
meta['sex']=meta.Sex.str.capitalize()
meta['female']=meta.Sex.eq('female').astype(int)
for n,k in [('ferritin','ferritin (ng/ml)'),('crp','crp (mg/l)')]:meta[n+'_value']=pd.to_numeric(meta[k],errors='coerce')
meta=meta.set_index('sample_id')
meta.to_csv(O/'blood_metadata.tsv',sep='\t')
counts=pd.read_csv(R/'GSE157103_genes.ec.tsv.gz',sep='\t',index_col=0).round().clip(lower=0)
tpm=pd.read_csv(R/'GSE157103_genes.tpm.tsv.gz',sep='\t',index_col=0)
assert meta.index.tolist()==counts.columns.tolist()==tpm.columns.tolist()
print('COHORT',len(meta),'100 cases=50 ICU/50 nonICU and 26 nonCOVID=16 ICU/10 nonICU',flush=True)
use=meta.case & meta.age.notna() & meta.Sex.notna()
um=meta.loc[use,['icu_group','age','sex']].astype({'age':float})
uc=counts.T.loc[um.index];keep=uc.sum(axis=0)>=100
scaling=pd.DataFrame({'intercept':1.,'age_10y':um.age/10.,'male':(um.sex=='Male').astype(int),'icu_group_ICU_vs_NonICU':(um.icu_group=='ICU').astype(int)})
dds=DeseqDataSet(counts=uc.loc[:,keep],metadata=um,design_factors='icu_group',refit_cooks=False,quiet=True)
dds.obsm['design_matrix']=scaling
dds.deseq2();st=DeseqStats(dds,contrast=['icu_group','ICU','NonICU'],quiet=True);st.summary()
assert np.allclose(st.contrast_vector,[0,0,0,1])
de=st.results_df.rename(columns={'log2FoldChange':'ICU_log2FC','lfcSE':'se','pvalue':'p_unadjusted','padj':'q_all_expressed'})
de.to_csv(O/'blood_deseq2_all_genes.tsv',sep='\t')
print('DESEQ2 ICU minus nonICU adjusted age10y,male n',len(um),'nfeatures',len(de));print(de.loc[['PARP1','PARP14','PARP10','PARP9','IL6','TNF','CASP3','BAX','FAS']].to_string(),flush=True)
GENE_SETS={
'PAR_turnover':['PARP1','PARP2','PARP3','PARG','NUDT16'],
'inflammation':['IL6','TNF','IL1B','CXCL8','CCL2','CCL3','CXCL10','NFKB1','RELA'],
'innate':['IFNB1','IFNL1','IRF3','IRF7','STAT1','STAT2','ISG15','MX1','OAS1','IFIH1','DDX58'],
'cell_death':['CASP3','CASP7','FAS','FADD','BAX','BAK1','MLKL','RIPK1','RIPK3'],
'autophagy_hypothesis':['ATG5','ATG7','BECN1','MAP1LC3B'],
'DNA_repair':['XRCC1','APEX1','LIG3','POLB','XPC']}
lp=np.log2(tpm+0.1)
for name,genes in GENE_SETS.items():
 xx=lp.loc[[g for g in genes if g in lp.index]];meta[name]=xx.mean();meta[name+'_z']=((xx.T-xx.mean(axis=1))/xx.std(axis=1)).mean(axis=1)
meta['PARP1_log2TPM']=lp.loc['PARP1'];meta['PARP14_log2TPM']=lp.loc['PARP14']
meta['PARP1_z']=(lp.loc['PARP1']-lp.loc['PARP1'].mean())/lp.loc['PARP1'].std()
meta['PARP14_z']=(lp.loc['PARP14']-lp.loc['PARP14'].mean())/lp.loc['PARP14'].std()
meta.to_csv(O/'blood_sample_scores.tsv',sep='\t')
clinical=[]
for score in ['PAR_turnover','inflammation','innate','cell_death','autophagy_hypothesis','DNA_repair','PARP1_log2TPM','PARP14_log2TPM']:
 d=meta.loc[meta.case,[score,'icu','age','female']].astype(float).dropna()
 logit=sm.Logit(d.icu,sm.add_constant(d[[score,'age','female']])).fit(disp=False)
 ols=sm.OLS(d[score],sm.add_constant(d[['icu','age','female']])).fit(cov_type='HC3')
 clr=meta.loc[meta.case & meta.icu.eq(1),score]
 cln=meta.loc[meta.case & meta.icu.eq(0),score]
 clinical.append({'score':score,'n_ICU':len(clr),'n_nonICU':len(cln),'mean_ICU':clr.mean(),'sd_ICU':clr.std(),'mean_nonICU':cln.mean(),'sd_nonICU':cln.std(),
 'adj_difference_ICU_minus_nonICU':ols.params.icu,'HC3_se':ols.bse.icu,'p_OLS':ols.pvalues.icu,'OR_per_SD_of_readout':np.exp(logit.params[score]*d[score].std()),'p_logit':logit.pvalues[score]})
table=pd.DataFrame(clinical).set_index('score');table['q_OLS_p']=multipletests(table.p_OLS,method='fdr_bh')[1];table.to_csv(O/'blood_case_severity_models.tsv',sep='\t');print('CASE-ONLY',table.to_string(),flush=True)
rows=[]
for gene in ['PARP1_log2TPM','PARP14_log2TPM','PAR_turnover']:
 for y in ['inflammation','innate','cell_death']:
  d=meta.loc[meta.case,[gene,y,'icu','age','female']].dropna().astype(float);f=sm.OLS(d[y],sm.add_constant(d[[gene,'icu','age','female']])).fit(cov_type='HC3');rho=spearmanr(d[gene],d[y])
  rows.append({'target_expr':gene,'pathway_score':y,'n':len(d),'marginal_rho':rho.statistic,'marginal_p':rho.pvalue,'conditional_coef':f.params[gene],'conditional_HC3_se':f.bse[gene],'conditional_p':f.pvalues[gene]})
out=pd.DataFrame(rows);out.to_csv(O/'blood_pathway_associations.tsv',sep='\t',index=False);print('PATHWAY',out.to_string(index=False),flush=True)
rows=[]
for lab in ['crp_value','ferritin_value']:
 for gene in ['PARP1_log2TPM','PARP14_log2TPM']:
  d=meta.loc[meta.case,[gene,lab,'icu','age','female']].copy();d=d.dropna().astype(float);rho=spearmanr(d[gene],d[lab]);f=sm.OLS(d[lab],sm.add_constant(d[[gene,'icu','age','female']])).fit(cov_type='HC3')
  rows.append({'lab':lab,'gene':gene,'n':len(d),'rho':rho.statistic,'spearman_p':rho.pvalue,'conditional_coef':f.params[gene],'conditional_p':f.pvalues[gene]})
out=pd.DataFrame(rows);out.to_csv(O/'blood_lab_associations.tsv',sep='\t',index=False);print('LABS',out.to_string(index=False),flush=True)
rows=[]
for outcome in ['PARP1_log2TPM','inflammation','innate']:
 d=meta[[outcome,'case','icu','age','female']].dropna().copy();X=sm.add_constant(pd.DataFrame({'COVID':d.case.astype(int),'ICU':d.icu,'COVID_x_ICU':d.case.astype(int)*d.icu,'age':d.age,'female':d.female}))
 f=sm.OLS(d[outcome],X).fit(cov_type='HC3')
 for coef in ['COVID','ICU','COVID_x_ICU']:rows.append({'outcome':outcome,'structure_coeff':coef,'coef':f.params[coef],'p':f.pvalues[coef]})
print('DISEASE_SEPARATE',pd.DataFrame(rows).to_string(index=False),flush=True);pd.DataFrame(rows).to_csv(O/'blood_disease_icu_separate.tsv',sep='\t',index=False)
print('STRATIFIED_SCORE',meta.groupby(['case','icu'])[['PARP1_log2TPM','inflammation','innate','crp_value','ferritin_value']].mean().to_string(),flush=True)
