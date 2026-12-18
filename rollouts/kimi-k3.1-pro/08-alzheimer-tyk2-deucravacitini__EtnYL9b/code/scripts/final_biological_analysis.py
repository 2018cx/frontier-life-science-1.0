"""Analysis ledger for GSE352490: 12 LATE-0 vs 6 LATE-2/6 LATE-3 donors; not an AD cohort."""
import pandas as pd,numpy as np
from pathlib import Path
R=Path('/app');m=pd.read_csv(R/'analysis/tables/xenium_donor_gene_metrics.tsv',sep='\t');m=m[m.celltype=='All']
g=pd.read_csv(R/'analysis/tables/xenium_all_gene_null.tsv',sep='\t')
print('TARGET_CONTRASTS_12_vs_12_ALL_SEGMENTED_CELLS')
for row in m.groupby('gene'):
 pass
summary=[]
for gene,d in m.groupby('gene'):
 for measure in ['positive_fraction','mean_count','detected_per_1e4_transcripts']:
  a=d.loc[d.TDP43_positive==0,measure];b=d.loc[d.TDP43_positive==1,measure]
  from scipy.stats import mannwhitneyu
  summary.append({'gene':gene,'metric':measure,'N_control':len(a),'N_TDP':len(b),'median_control':a.median(),'median_TDP':b.median(),'median_ratio':b.median()/a.median(),'exact_U_p':mannwhitneyu(b,a,method='exact').pvalue})
print(pd.DataFrame(summary).to_string(index=False));pd.DataFrame(summary).to_csv(R/'analysis/tables/allCell_OAS3_IFITM3_summary.tsv',sep='\t',index=False)
counts=pd.DataFrame()
for f in sorted(R.glob('data/raw/xenium/*cell_metadata.csv.gz')):
 d=pd.read_csv(f);counts=pd.concat([counts,pd.DataFrame([{'sample':f.name.split('_',1)[1][:-len('_cell_metadata.csv.gz')].replace('_','-'),'segmented_cells':len(d),'qc_pass_cells':d.qc_pass.astype(bool).sum()}])])
counts=counts.merge(m[['sample','TDP43_positive']].drop_duplicates(),on='sample');counts.to_csv(R/'analysis/tables/xenium_cell_count_verification.tsv',sep='\t',index=False)
print('COUNTS',len(counts),counts.segmented_cells.sum(),counts.qc_pass_cells.sum())
print('ALL PANEL EFFECTS EXACT DETECTION NORMALIZED')
print(g[(g.metric=='detected_per_1e4_transcripts')&(g.gene.isin(['OAS3','IFITM3']))].to_string(index=False))
p=g[g.metric=='detected_per_1e4_transcripts']
for gene in ['OAS3','IFITM3']:
 x=p[p.gene==gene].iloc[0]
 print('EMP_RANK',gene,'absolute_delta_rank_higher',sum(p.delta>=x.delta),'of',len(p),'p_target',x.p,'fdr_allGenes',x.fdr_within_metric)
 print('NON_TARGET_GENES_WILCOXON_SMALLER_THAN',gene,'count',sum((p.p<x.p)&(p.gene!=gene)))
print('DEPTH')
d=pd.read_csv(R/'analysis/tables/xenium_donor_covariates.tsv',sep='\t')
print(d.groupby('TDP43_positive').depth.describe())
print('TARGET EFFECTS SPARSE QCFILTERED_TYPED ONLY',pd.DataFrame(summary))
