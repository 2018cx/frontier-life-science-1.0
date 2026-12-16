import pandas as pd,numpy as np
p='/app/analysis/downloads/MCF7_c903R1.read_count.tsv.gz';d=pd.read_csv(p,sep='\t')
y='CRISPR_C6377393.sample';b='ERS717283.plasmid'
d['lfc']=np.log2((d[y]+1)/(d[b]+1))
# normalize each library comparison to its guide-level global median (empirical control distribution)
d['lfc_norm']=d.lfc-d.lfc.median()
g=d.groupby('gene').lfc_norm.agg(['median','mean','size']).rename(columns={'median':'guide_median','mean':'guide_mean'})
for gene in ['PRMT5','RPL5','NONO','RBM10','GAPDH']:
 if gene in g.index:print(gene,g.loc[gene].to_dict())
print('global guide median',d.lfc.median(),'PRMT5 guides')
print(d[d.gene=='PRMT5'][['sgRNA',y,b,'lfc','lfc_norm']].to_string(index=False))
print('PRMT5 percentile among genes (lower=more depleted)',round((g.guide_median<=g.loc['PRMT5','guide_median']).mean()*100,2),'of',len(g))
print('genes <= PRMT5',int((g.guide_median<=g.loc['PRMT5','guide_median']).sum()))
