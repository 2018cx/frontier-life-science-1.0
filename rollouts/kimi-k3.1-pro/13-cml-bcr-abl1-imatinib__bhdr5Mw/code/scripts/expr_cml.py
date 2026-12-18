import pandas as pd,io,numpy as np
from scipy.stats import mannwhitneyu
# RNAseq raw summary from primary CML. Full sequencing fusion detection is separate.
s=pd.read_csv('analysis/data/GSE100026_expressed_gene_RPKM.txt.gz',sep='\t');s.set_index('Gene',inplace=True)
for key in ['ABL1','BCR','CRKL','STAT5A','STAT5B']:
 print('TARGET',s[s.GeneSymbol==key].to_string())
# compare expr expression in PBMC CML vs normals quantitative as association only.
meta=open('analysis/data/GSE100026_samples.soft').read();
# use explicit columns, no curated interpretation
cols=s.filter(regex='CML-CP|Ctrl'); z=cols+0.1;cp=[c for c in cols if c.startswith('CML')];n=[c for c in cols if c.startswith('Ctrl')]
s['delta_mean_RPKM']=cols[cp].mean(axis=1)-cols[n].mean(axis=1);s['MW_p']=[mannwhitneyu(cols.loc[i,cp],cols.loc[i,n]).pvalue for i in cols.index]
from statsmodels.stats.multitest import multipletests
s['fdr']=multipletests(s.MW_p,method='fdr_bh')[1]
print('DE_PRIMARY',s[s.GeneSymbol.isin(['ABL1','BCR','CRKL'])][['GeneSymbol']+cp+n+['delta_mean_RPKM','MW_p','fdr']].to_string(index=False))
print('COMPLETE',len(cols),'MIN_FDR',s.fdr.min(),'SIGN',int((s.fdr<.05).sum()))
s.to_csv('analysis/data/GSE100026_association_reanalysis.csv')
# Patient array second independent association only, proper annotation.
s2=pd.read_csv('analysis/data/GSE5550_series_matrix.txt.gz',compression='gzip',sep='\t',comment='!',quotechar='"').set_index('ID_REF')
from scipy.stats import ttest_ind
print('GSE5550_SHAPE',s2.shape,'N_CLASSES columns',s2.columns)
ids=pd.read_csv(io.StringIO(open('analysis/data/GPL201.soft').read()),sep='\t',header=None)
print('PLATFORM201_START',ids.head(),ids.shape)
