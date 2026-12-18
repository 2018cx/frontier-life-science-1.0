from pathlib import Path
import pandas as pd,numpy as np,json
from scipy import stats
r=Path('/app/analysis/raw'); o=Path('/app/analysis/results')
# Raw model-specific EGFR variant calls; all other phenotypes kept as left-joined to screened lines.
mut=pd.read_csv(r/'CMP_mutations_summary_20260724.csv.gz'); e=mut[mut.gene_symbol.eq('EGFR')].drop_duplicates('model_id')
can=mut[mut.gene_symbol.eq('EGFR')]
canon=can[(can.effect.eq('inframe') & can.protein_mutation.fillna('').str.match(r'p.[A-Z](74[4-9]|75[0-9]|76[0-1])_'))|can.protein_mutation.eq('p.L858R')]
status=pd.DataFrame({'model_id':can.model_id.unique()})
status['exon19']=status.model_id.isin(canon[~canon.protein_mutation.eq('p.L858R')].model_id)
status['L858R']=status.model_id.isin(canon[canon.protein_mutation.eq('p.L858R')].model_id)
status['activating']=status.exon19|status.L858R
status['other_EGFR']=status.model_id.isin(can[~can.model_id.isin(canon.model_id)].model_id)
f=pd.read_pickle(r/'GDSC2_fitted_dose_response.pkl');print('Raw osimertinib rows',f.DRUG_ID.eq(1919).sum(),'unique lines',f[f.DRUG_ID.eq(1919)].SANGER_MODEL_ID.nunique())
f=f[f.DRUG_ID.eq(1919)].merge(status,left_on='SANGER_MODEL_ID',right_on='model_id',how='left')
f[['exon19','L858R','activating','other_EGFR']]=f[['exon19','L858R','activating','other_EGFR']].fillna(False).infer_objects(copy=False)
ns=f[f.CANCER_TYPE.eq('Non-Small Cell Lung Carcinoma')].copy()
assert len(f)==957 and len(ns)==88
print('NSCLC',len(ns),'canonical',ns.activating.sum(),'other EGFR without canonical',((~ns.activating)&ns.other_EGFR).sum())
outputs=[]
for label,positive in [('canonical',ns.activating),('exon19del',ns.exon19),('L858R',ns.L858R)]:
 a=ns[positive].LN_IC50;b=ns[~positive & ~ns.activating & ~ns.other_EGFR].LN_IC50
 d=a.mean()-b.mean();u=stats.mannwhitneyu(a,b,alternative='less')
 rng=np.random.default_rng(20261216);boot=rng.choice(a,(20000,len(a)),replace=True).mean(1)-rng.choice(b,(20000,len(b)),replace=True).mean(1)
 result={'group':label,'n_canonical':len(a),'n_control':len(b),'mean_ln_IC50':a.mean(),'mean_control_ln_IC50':b.mean(),'difference':d,'IC50_fold_ratio':float(np.exp(d)),'mann_whitney_less_p':u.pvalue,'bootstrap_CI':np.quantile(boot,[.025,.975]).tolist()}
 outputs.append(result);print(result)
 print(ns[positive][['CELL_LINE_NAME','SANGER_MODEL_ID','LN_IC50','AUC','RMSE']].to_string(index=False))
f.to_csv(o/'GDSC_full_genotyped_drug_response.tsv',sep='\t',index=False)
ns.to_csv(o/'GDSC_NSCLC_validated.tsv',sep='\t',index=False)
# PRISM valid string-keyed matrix rows and metadata merge, fixed matrix identity constraints.
pr=pd.read_csv(o/'PRISM_osimertinib_line_doses.tsv',sep='\t').drop_duplicates(['DepMap_ID','dose_uM'])
g=pd.read_csv(o/'depmap_egfr_genotypes.tsv',sep='\t')
pr=pr.merge(g[['ModelID','CellLineName','activating','exon19','L858R','OncotreeSubtype','EGFR_records','primary_parent']],left_on='DepMap_ID',right_on='ModelID',how='left')
pr['LUAD']=pr.OncotreeSubtype.eq('Lung Adenocarcinoma')
pr['other_EGFR']=pr.EGFR_records.fillna('').str.contains('p.')&~pr.activating.fillna(False)
pr.to_csv(o/'PRISM_validated_line_doses.tsv',sep='\t',index=False)
prism=[]
for dose in [.625,2.5]:
 d=pr[(pr.dose_uM==dose)&pr.LUAD&pr.primary_parent.fillna(False)]
 a=d[d.activating.fillna(False)].log2FC;b=d[~d.activating.fillna(False)&~d.other_EGFR].log2FC
 u=stats.mannwhitneyu(a,b,alternative='less')
 print('PRISM',dose,'uM canonical',len(a),'controls',len(b),'means',a.mean(),b.mean(),'MW less',u.pvalue)
 print(d[d.activating.fillna(False)][['CellLineName','dose_uM','log2FC','median_lfc','sd_lfc','replicates','EGFR_records']].to_string(index=False))
 prism.append(dict(dose_uM=dose,n_canonical=len(a),n_controls=len(b),mutant_mean_log2FC=a.mean(),noncanonical_mean_log2FC=b.mean(),MW_less_p=u.pvalue))
(o/'validated_drug_statistics.json').write_text(json.dumps({'GDSC':outputs,'PRISM':prism},indent=2))
# Direct coordinate quantitative output already computed; copy audit version of EHGs polypeptide matches.
