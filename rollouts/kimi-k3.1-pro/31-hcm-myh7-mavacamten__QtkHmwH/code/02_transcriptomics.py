#!/usr/bin/env python3
from pathlib import Path
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/'data'/'raw'
TABLES=ROOT/'analysis'/'tables'
annotation=pd.read_csv(RAW/'GSE326721_normcounts.txt.gz',sep='\t',usecols=['ID','Name']).drop_duplicates('ID').set_index('ID').Name

def test(counts,metadata,factor,contrast,label):
 keep=(counts.sum(axis=1)>=20)&(counts.gt(0).sum(axis=1)>=3)
 counts=counts.loc[keep]
 print(label,'samples',metadata[factor].value_counts().to_dict(),'genes',len(counts),flush=True)
 dds=DeseqDataSet(counts=counts.T.round().astype(int),metadata=metadata,design=f'~ {factor}',refit_cooks=True,inference=DefaultInference(n_cpus=2))
 dds.deseq2()
 stats=DeseqStats(dds,contrast=[factor,contrast[0],contrast[1]],inference=DefaultInference(n_cpus=2))
 stats.summary()
 result=stats.results_df
 result['gene_symbol']=annotation.reindex(result.index)
 result.to_csv(TABLES/(label+'.csv'))
 print(label,'significant',int((result.padj<.05).sum()))
 print(result.sort_values('padj').head(20).to_string())
 print(label,'selected sarcomere/remodeling genes')
 print(result[result.gene_symbol.isin(['Myh7','Myh6','Mybpc3','Nppa','Nppb','Actc1','ACTC1','MYH7','MYH6','MYBPC3','NPPA','NPPB','BRAF'])].to_string())
 return result

counts=pd.read_csv(RAW/'GSE326720_counts.csv.gz',index_col=0)
sel=[c for c in counts if c.startswith('KI_')]
m=pd.DataFrame({'treatment':['mavacamten' if c.endswith('MAVA') else 'control' for c in sel]},index=sel)
res_t=test(counts[sel],m,'treatment',('mavacamten','control'),'GSE326720_KI_mavacamten_vs_control')
sel=[c for c in counts if c.endswith('CTRL')]
m=pd.DataFrame({'genotype':['KI' if c.startswith('KI_') else 'WT' for c in sel]},index=sel)
res_ki=test(counts[sel],m,'genotype',('KI','WT'),'GSE326720_KI_vs_WT')

norm=pd.read_csv(RAW/'GSE326721_normcounts.txt.gz',sep='\t').set_index(['ID','Name'])
sel=list(norm.columns[:8])
wt_ki=(norm.loc[:,[c for c in sel if '18' in c and c.startswith('KI')]].mean(1)-norm.loc[:,[c for c in sel if '18' in c and c.startswith('WT')]].mean(1)).rename('independent_age18_log2mean_difference').to_frame()
wt_ki['model_log2FC']=res_ki.log2FoldChange.reindex(wt_ki.index.get_level_values('ID')).values
valid=wt_ki.dropna()
print('within-mutant model vs separate 18wk log2 mean difference Pearson',valid.corr().iloc[0,1], 'n',len(valid))
wt_ki.to_csv(TABLES/'GSE326721_age18_replication.csv')

human=pd.read_csv(RAW/'GSE332763_counts.csv.gz').set_index('Gene')
control=[c for c in human if c.startswith('CM_31_')]
for prefix,label in [('CM_MYH7R663H','GSE332763_MYH7R663H_vs_healthy'),('CM_BRAFT599R','GSE332763_BRAFT599R_vs_healthy')]:
 mutants=[c for c in human if c.startswith(prefix)]
 cols=control+mutants
 m=pd.DataFrame({'genotype':['control']*len(control)+['mutant']*len(mutants)},index=cols)
 test(human[cols],m,'genotype',('mutant','control'),label)
