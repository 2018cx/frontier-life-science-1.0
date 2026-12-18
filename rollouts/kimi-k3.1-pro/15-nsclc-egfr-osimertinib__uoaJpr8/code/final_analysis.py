from pathlib import Path
import pandas as pd,numpy as np,json
from scipy import stats
from Bio.PDB import MMCIF2Dict
r=Path('/app/analysis/raw');o=Path('/app/analysis/results');summary={}
models=pd.read_csv(r/'CMP_model_list_20261013.csv')
fits=pd.read_csv(o/'GDSC_osimertinib_model_genotypes.tsv',sep='\t').drop(columns=['cancer_type_detail'],errors='ignore').merge(models[['model_id','model_name','cancer_type','cancer_type_detail','BROAD_ID']],on='model_id',how='left')
ns=fits[fits.cancer_type.eq('Non-Small Cell Lung Carcinoma')].copy()
print('GDSC model counts',fits.SANGER_MODEL_ID.nunique() if 'SANGER_MODEL_ID' in fits else len(fits),'NSCLC',len(ns))
assert len(ns)==88
statsrows=[]
for label,mut in [('all canonical',ns.activating),('exon19del',ns.exon19 if 'exon19' in ns else ns['class'].eq('exon19del')),('L858R',ns['class'].eq('L858R'))]:
 mut=mut.fillna(False)
 a=ns[mut];b=ns[~mut & ~ns.other_EGFR.fillna(False)]
 delta=a.LN_IC50.mean()-b.LN_IC50.mean()
 w=stats.ttest_ind(a.LN_IC50,b.LN_IC50,equal_var=False)
 u=stats.mannwhitneyu(a.LN_IC50,b.LN_IC50,alternative='less')
 rng=np.random.default_rng(42);boot=rng.choice(a.LN_IC50,(20000,len(a)),replace=True).mean(1)-rng.choice(b.LN_IC50,(20000,len(b)),replace=True).mean(1)
 a21=a.LN_IC50.apply(np.exp).mean();b21=b.LN_IC50.apply(np.exp).mean()
 print(label,'n positive',len(a),'n control',len(b),'mean logIC50',a.LN_IC50.mean(),b.LN_IC50.mean(),'fold',np.exp(delta),'Pless',u.pvalue,'Welch',w.pvalue,'boot',np.quantile(boot,[0.025,0.975]))
 print(a[['CELL_LINE_NAME','model_id','LN_IC50','AUC','RMSE']].to_string(index=False))
 statsrows.append(dict(label=label,n_positive=len(a),n_control=len(b),mean_ln_ic50=a.LN_IC50.mean(),mean_control_ln_ic50=b.LN_IC50.mean(),ratio_of_geometric_means=np.exp(delta),MW_p=u.pvalue,welch_p=w.pvalue,bootstrap_low=bh if False else np.quantile(boot,.025),bootstrap_high=np.quantile(boot,.975)))
summary['gdsc_nsclc']=statsrows
ns.to_csv(o/'GDSC_nsclc_analysis.tsv',sep='\t',index=False)
# actual prism carrier meta / tests; here code looks only at actual column names.
pr=pd.read_csv(o/'PRISM_DepMap_genotyped_line_doses.tsv',sep='\t');print('prism columns',pr.columns.tolist())
canonical=set(pd.read_csv(o/'depmap_egfr_genotypes.tsv',sep='\t').query('activating').ModelID)
pr=pr.drop_duplicates(subset=['DepMap_ID','dose_uM']);pr['canonical']=pr.DepMap_ID.isin(canonical)
assert pr[pr.ccle_name=='HCC827_LUNG'].dose_uM.nunique()==8
print('PRISM canonical observations',pr[~pr.CellLineName.isna()&pr.canonical][['CellLineName','dose_uM','log2FC','sd_lfc','replicates']].to_string(index=False))
rows=[]
for dose in [.625,2.5]:
 p=pr[(pr.dose_uM==dose)&pr.strict_LUAD]
 a=p[p.canonical].log2FC;b=p[~p.canonical&p.ModelID.notna()].log2FC
 if len(a):
  print('PRISM dose',dose,'n carriers',len(a),'n LUAD negative',len(b),'log2FCs',a.to_dict(), 'negativemean',b.mean(),'MW less p',stats.mannwhitneyu(a,b,alternative='less').pvalue)
  rows.append(dict(dose=dose,n_mutant=len(a),n_control=len(b),mutant_mean_log2fc=a.mean(),control_mean_log2fc=b.mean(),MW_less_p=stats.mannwhitneyu(a,b,alternative='less').pvalue))
summary['prism']=rows
# Record reference distributions; no i-th replicate assumed biological n.
print('PRISM noncanonical group excluded other EGFR carrier group count',pr[(pr.dose_uM==.625)&pr.strict_LUAD&~pr.canonical&pr.other_EGFR if 'other_EGFR' in pr else pr.strict_LUAD].shape[0])
(o/'final_summary_pre.json').write_text(json.dumps(summary,indent=2,default=str))
