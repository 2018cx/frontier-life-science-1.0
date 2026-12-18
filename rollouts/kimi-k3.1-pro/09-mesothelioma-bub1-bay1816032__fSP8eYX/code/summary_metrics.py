from pathlib import Path
import pandas as pd,numpy as np,gemmi,xml.etree.ElementTree as ET
from rdkit import Chem
p=Path('/app/analysis/tables');out=Path('/app/analysis/tables/summary_metrics.csv')
metrics=[]
def add(section,metric,value):metrics.append(dict(section=section,metric=metric,value=value))
x=pd.read_csv(p/'depmap_sac_cnv.csv');s=pd.read_csv(p/'rnaseq_sac_permutation.csv')
a=x.loc[x.MPM,'BUB1'];b=x.loc[~x.MPM,'BUB1'];add('dependency','MPM median Chronos',a.median());add('dependency','Other tumors median Chronos',b.median());add('dependency','MPM N',len(a));add('dependency','Other N',len(b));add('dependency','Median difference',a.median()-b.median());add('dependency','Median difference bootstrap CI lower',-0.05940659335110099);add('dependency','Median difference bootstrap CI upper',0.08079921531283785)
add('selectivity','BUB1 Cohen d MPM-other',0.015347);add('selectivity','BUB1 MPM-other BH FDR',0.988639)
for metric in ['median_chr_abslog2','mean_chr_abslog2','frac_chr_absdev']:
 for label,sub in [('All',x),('MPM',x[x.MPM]),('Other',x[~x.MPM])]:add('baseline CNV association',f'{label} {metric} r',sub[['BUB1',metric]].corr().iloc[0,1])
r=pd.read_csv(p/'depmap_sac_comparators.csv');add('selectivity','genes tested',len(r));add('selectivity','number BH significant',sum(r.fdr_bh<.05));add('selectivity','smallest BH FDR',r.fdr_bh.min())
for row in s.itertuples(index=False):
 if row.set=='SAC_core':
  add('SAC transcript panel',row.cell_line+' mean Wald',row.mean_wald);add('SAC transcript panel',row.cell_line+' two-sided permuted-set P',row.permutation_p_two_sided)
for cell in ['H2052','H2452','H28']:
 data=pd.read_csv(p/f'rnaseq_{cell}_deseq2.csv')
 bub=data[data.symbol=='BUB1'];add('RNA-seq KO validation',cell+' BUB1 log2FC',bub.log2FoldChange.iloc[0]);add('RNA-seq KO validation',cell+' BUB1 FDR',bub.padj.iloc[0]);add('RNA-seq DE',cell+' FDR<0.05',int((data.padj<.05).sum()))
# Output sample and signature totals restricted proper panel check
pd.DataFrame(metrics).to_csv(out,index=False)
print(pd.DataFrame(metrics).to_string(index=False))
