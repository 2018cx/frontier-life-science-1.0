from pathlib import Path
import pandas as pd,numpy as np
from scipy import stats
r=Path('/app/analysis/raw');o=Path('/app/analysis/results')
for measure in ['fold_change','scaled_bayesian_factors']:
 p=r/f'Sanger_fitness/Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_{measure}_values_20250624.tsv'
 x=pd.read_csv(p,sep='\t',low_memory=False)
 x=x.rename(columns={'Unnamed: 1':'symbol','Unnamed: 2':'ensembl_gene_id'})
 meta=x[['model_name']].iloc[:3].T.rename(index={'model_name':'metadata'})
meta.columns=['value']
meta['metadata']=meta.value
meta=meta.T
 egfr=x[x['symbol'].eq('EGFR')].iloc[0]
 kras=x[x['symbol'].eq('KRAS')].iloc[0]
 nonessential=x[x['symbol'].isin(['A1BG','A1CF','A2M'])].iloc[0]
 names=egfr.index[:0]
 d=pd.DataFrame({'value':pd.to_numeric(egfr[names],errors='coerce'),'model_id':meta.loc['model_id',names].values,'source':meta.loc['source',names].values,'qc':meta.loc['qc_pass',names].values,'model_name':names})
 d['KRAS']=pd.to_numeric(kras[names],errors='coerce').values;d['nonessential_panel']=pd.to_numeric(nonessential[names],errors='coerce').values
 m=pd.read_csv(r/'CMP_model_list_20261013.csv')[['model_id','model_name','tissue','cancer_type','cancer_type_detail','BROAD_ID','parent_id']]
 d=d.merge(m,on='model_id',how='left',suffixes=('_screen','_model'))
 d=d[d.source.eq('Sanger') & d.qc.eq('TRUE') & d.tissue.eq('Lung')]
 mut=pd.read_csv(r/'CMP_mutations_summary_20260724.csv.gz');e=mut[mut.gene_symbol.eq('EGFR')]
 can=e[(e.effect.eq('inframe') & e.protein_mutation.fillna('').str.match('p.[A-Z](74[4-9]|75[0-9]|7[6][0-1])_'))|e.protein_mutation.eq('p.L858R')]
 d['exon19']=d.model_id.isin(can[~can.protein_mutation.eq('p.L858R')].model_id)
 d['L858R']=d.model_id.isin(can[can.protein_mutation.eq('p.L858R')].model_id)
 d['activating']=d.exon19|d.L858R
 d['other_EGFR']=~d.activating & d.model_id.isin(e.model_id)
 d=d[~d.parent_id.notna()]
 d.to_csv(o/f'Sanger_lung_EGFR_{measure}.tsv',sep='\t',index=False)
 print('\nMEASURE',measure,'lung lines Sanger only',len(d),'canonical positive',d.activating.sum())
 print(d[['model_id','model_name_screen','value','KRAS','nonessential_panel','cancer_type_detail','exon19','L858R','other_EGFR']].sort_values('value').to_string(index=False))
 for subset,name in [(d[d.cancer_type_detail.eq('Lung Adenocarcinoma')],'LUAD')]:
  a=subset[subset.activating].value;b=subset[~subset.activating&~subset.other_EGFR].value
  if len(a):print(name,'n',len(a),len(b),'mean medians',a.mean(),a.median(),b.mean(),b.median(),'MW alternative less',stats.mannwhitneyu(a,b,alternative='less'), 'welch',stats.ttest_ind(a,b,equal_var=False))
