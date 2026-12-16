import pandas as pd,numpy as np
f='/app/analysis/CanDI_CRISPR_gene_effect.csv'
# identify MPM IDs
m=pd.read_csv('/app/analysis/candi_depmap_bub1_merged.csv'); ids=m.loc[m.is_mpm,'DepMap_ID'].tolist()
# read only gene + MPM columns
d=pd.read_csv(f,usecols=['gene']+ids)
print(d.shape)
for c in ids:
 x=d[['gene',c]].dropna(); rank=(x[c] < x.loc[x.gene=='BUB1',c].iloc[0]).sum()+1
 print(c,'BUB1',x.loc[x.gene=='BUB1',c].iloc[0],'rank',rank,'of',len(x),'percentile',100*rank/len(x))
