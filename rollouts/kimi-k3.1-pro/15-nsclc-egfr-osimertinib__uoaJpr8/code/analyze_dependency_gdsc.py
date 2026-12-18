from pathlib import Path
import pandas as pd, numpy as np
from scipy import stats
import statsmodels.api as sm
raw=Path('/app/analysis/raw');out=Path('/app/analysis/results')
g=pd.read_csv(out/'depmap_egfr_genotypes.tsv',sep='\t')
g['other_egfr']=g.EGFR_records.fillna('').str.contains('p.')
g['canonical_class']=np.select([g.exon19,g.L858R],['exon19del','L858R'],'noncanonical')
effect=pd.read_csv(raw/'CRISPRGeneEffect.csv',index_col=0,usecols=[0]).reset_index(names='ModelID')
for gene in ['EGFR (1956)','KRAS (3845)','BRAF (673)','SOX10 (6663)','RPL7 (6129)']:
 s=pd.read_csv(raw/'CRISPRGeneEffect.csv',index_col=0,usecols=['ModelID' if False else 0],nrows=0)
 # read by callable, no assumptions on column index
 effect=gene_read(gene) if False else effect
# parse header efficiently into gene-to-column selection
import csv
with (raw/'CRISPRGeneEffect.csv').open() as f:header=next(csv.reader(f))
for gene in ['EGFR (1956)','KRAS (3845)','BRAF (673)','SOX10 (6663)','RPL7 (6129)']:
 column=header.index(gene)
 v=pd.read_csv(raw/'CRISPRGeneEffect.csv',index_col=0,usecols=[0,column]).reset_index(names='ModelID')
 effect=effect.merge(v,on='ModelID')
gene=effect.merge(g,on='ModelID')
gene=gene[gene.DepmapModelType.ne('Organoid') & gene.DepmapModelType.ne('Cell Line PD')]
gene=gene[gene.OncotreeLineage.eq('Lung') & (gene.OncotreePrimaryDisease=='Non-Small Cell Lung Cancer')]
gene=gene[gene.primary_parent & ~g.EngineeredModel.notna() if False else gene.primary_parent]
gene=gene[~gene.EngineeredModel.fillna('').str.contains('knock|knock down',case=False)]
gene['is_LUAD']=gene.OncotreeSubtype.eq('Lung Adenocarcinoma')
gene.to_csv(out/'CRISPR_lung_model_level.tsv',sep='\t',index=False)

def summary(x,y,path=None):
 a=x[x[y].eq('Lung Adenocarcinoma')];b=x[x[y].eq('Non-Small Cell Lung Cancer')];
 return a,b
rows=[]
for label,(x,controls) in {
 'LUAD_canonical_vs_noncanonical':(gene[gene.is_LUAD & gene.activating],gene[gene.is_LUAD & ~gene.activating & ~gene.other_egfr]),
 'all_NSCLC_canonical_vs_noncanonical':(gene[gene.activating],gene[~gene.activating & ~gene.other_egfr]),
 'LUAD_exon19_vs_noncanonical':(gene[gene.is_LUAD & gene.exon19],gene[gene.is_LUAD & ~gene.activating & ~gene.other_egfr]),
 'LUAD_L858R_vs_noncanonical':(gene[gene.is_LUAD & gene.L858R],gene[gene.is_LUAD & ~gene.activating & ~gene.other_egfr]),
}.items():
 for measure in ['EGFR (1956)']:
  a=x[measure].dropna(); b=controls[measure].dropna()
  if not len(a):continue
  u=stats.mannwhitneyu(a,b,alternative='less'); tt=stats.ttest_ind(a,b,equal_var=False)
  exact=np.mean([np.mean(a-bb) for bb in b])
  boot=rng=(np.random.default_rng(20261216).choice(a,(10000,len(a)),replace=True).mean(axis=1)-np.random.default_rng(12345).choice(b,(10000,len(b)),replace=True).mean(axis=1))
  rows.append(dict(contrast=label,n_positive=len(a),n_control=len(b),positive_lines=';'.join(x.CellLineName),positive_mean=a.mean(),control_mean=b.mean(),mean_difference=a.mean()-b.mean(),difference_WT_control_empirical95CI=str(np.quantile(boot,[.025,.975]).round(3).tolist()),welch_p=tt.pvalue,mann_whitney_less_p=u.pvalue,CL_probability_a_less_control=exact))
  print('\n',label,'n',len(a),len(b),'means',a.mean(),b.mean(),'difference',a.mean()-b.mean(),'MW',u,'Welch',tt)
  print(x[['CellLineName']+([ 'EGFR_records'] if hasattr(x,'EGFR_records') else [])+[measure]].to_string(index=False))
  print('Controls exclude',len(gene[(~gene.is_LUAD)&gene.OncotreeSubtype.notna()]),'other NSCLC')
  print('boot 95% CI',np.quantile(boot,[.025,.975]))
  # relative ranks
  allz=gene[gene.is_LUAD & ~gene.activating & ~gene.other_egfr][measure]
  for val in a:print('empirical lower tail P vs control',val,(allz<val).mean())
pd.DataFrame(rows).to_csv(out/'CRISPR_comparisons.tsv',sep='\t',index=False)
print('KRAS positive control example canonical EGFR model',gene[['CellLineName','activating','EGFR (1956)','KRAS (3845)']].to_string(index=False))

# GDSC models genotyped from independent near-raw calls, including read VAF.
mm=pd.read_csv(raw/'CMP_mutations_summary_20260724.csv.gz')
e=mm[mm.gene_symbol.eq('EGFR')]
canon=e[e.protein_mutation.fillna('').str.startswith(('p.E746_','p.E747_','p.E748_','p.E749_','p.L747_','p.S752del','p.T751_','p.L858R')) & (e.effect.eq('inframe')|e.protein_mutation.eq('p.L858R'))]
dels=canon[~canon.protein_mutation.eq('p.L858R')]
status=pd.DataFrame({'model_id':e.model_id.unique()});status['exon19']=status.model_id.isin(dels.model_id);status['L858R']=status.model_id.isin(canon[canon.protein_mutation.eq('p.L858R')].model_id)
status['activating']=status.exon19|status.L858R;status['other_EGFR']=status.model_id.isin(e[~e.model_id.isin(canon.model_id)].model_id)
fits=pd.read_pickle(raw/'GDSC2_fitted_dose_response.pkl');fits=fits[fits.DRUG_ID.eq(1919)]
drug=fits.merge(status,left_on='SANGER_MODEL_ID',right_on='model_id',how='left')
models=pd.read_csv(raw/'CMP_model_list_20261013.csv');drug=drug.merge(models[['model_id','model_name','tissue','cancer_type','cancer_type_detail','BROAD_ID','parent_id','model_comments']],on='model_id',how='left')
drug['LUAD']=drug.cancer_type_detail.eq('Lung Adenocarcinoma');drug['class']=np.where(drug.exon19,'exon19del',np.where(drug.L858R,'L858R','noncanonical'))
drug[['model_id','CELL_LINE_NAME','class','activating','other_EGFR','exon19','L858R','LN_IC50','AUC','RMSE','Z_SCORE','cancer_type_detail']].to_csv(out/'GDSC_osimertinib_model_genotypes.tsv',sep='\t',index=False)
records=[]
for label,test,ctrl in [
 ('LUAD_canonical_vs_noncanonical',drug.LUAD&drug.activating.fillna(False),drug.LUAD&~drug.activating.fillna(False)),
 ('NSCLC_canonical_vs_noncanonical',drug.CANCER_TYPE.eq('Non-Small Cell Lung Carcinoma')&drug.activating.fillna(False),drug.CANCER_TYPE.eq('Non-Small Cell Lung Carcinoma')&~drug.activating.fillna(False)),
 ('all_cancer_canonical_vs_noncanonical',drug.activating.fillna(False),~drug.activating.fillna(False)),
 ('NSCLC_ex19_vs_noncanonical',drug.CANCER_TYPE.eq('Non-Small Cell Lung Carcinoma')&drug.exon19.fillna(False),drug.CANCER_TYPE.eq('Non-Small Cell Lung Carcinoma')&~drug.activating.fillna(False)),
 ('NSCLC_L858R_vs_noncanonical',drug.CANCER_TYPE.eq('Non-Small Cell Lung Carcinoma')&drug.L858R.fillna(False),drug.CANCER_TYPE.eq('Non-Small Cell Lung Carcinoma')&~drug.activating.fillna(False)),
]:
 a=drug.loc[test,'LN_IC50'].dropna();b=drug.loc[ctrl,'LN_IC50'].dropna()
 u=stats.mannwhitneyu(a,b,alternative='greater');t=stats.ttest_ind(a,b,equal_var=False)
 rng=np.random.default_rng(42);diff=rng.choice(a,(20000,len(a)),replace=True).mean(axis=1)-rng.choice(b,(20000,len(b)),replace=True).mean(axis=1)
 print('\nGDSC',label,len(a),len(b),'means',a.mean(),b.mean(),'diff ln',a.mean()-b.mean(),'fold',np.exp(a.mean()-b.mean()),'MW greater P',u.pvalue,'Welch',t.pvalue,'boot',np.quantile(diff,[.025,.975]))
 print(drug.loc[test,['CELL_LINE_NAME','model_id','LN_IC50','AUC','RMSE']].to_string(index=False))
 records.append(dict(contrast=label,n_positive=len(a),n_control=len(b),positive_mean_lnIC50=a.mean(),control_mean_lnIC50=b.mean(),lnIC50_difference=a.mean()-b.mean(),IC50_fold=np.exp(a.mean()-b.mean()),MW_greater_p=u.pvalue,welch_p=t.pvalue,boot_low_high=str(np.quantile(diff,[.025,.975]).tolist())))
pd.DataFrame(records).to_csv(out/'GDSC_comparisons.tsv',sep='\t',index=False)
print('\nN mutant responses per class')
print(drug[(drug.CANCER_TYPE=='Non-Small Cell Lung Carcinoma')&drug.activating.fillna(False)][['CELL_LINE_NAME','model_id','model_name','class','LN_IC50','AUC','RMSE','model_comments']].to_string(index=False))
