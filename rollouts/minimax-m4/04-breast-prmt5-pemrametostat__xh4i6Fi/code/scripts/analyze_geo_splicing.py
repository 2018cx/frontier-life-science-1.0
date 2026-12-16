import numpy as np,pandas as pd
from scipy import stats
D='/app/data/geo/GSE236497/'
sp=pd.read_csv(D+'GSE236497_diffSplice_PSI_tpm_Pem500nM-PSI_tpm_Pem0nM.csv.gz')
ir=pd.read_csv(D+'GSE236497_diff_ir_Pem500nM-Pem0nM.tsv.gz',sep='\t')
# BH for SUPPA p values
p=sp.iloc[:,0].to_numpy();o=np.argsort(p);q=p[o]*len(p)/np.arange(1,len(p)+1);q=np.minimum.accumulate(q[::-1])[::-1];f=np.empty(len(p));f[o]=np.clip(q,0,1);sp['fdr']=f
sig=sp[sp.fdr<.05]
print('SUPPA events',len(sp),'fdr<.05',len(sig),'positive dPSI',(sig.iloc[:,1]>0).sum(),'negative',(sig.iloc[:,1]<0).sum(),'median dPSI',sig.iloc[:,1].median())
print('all median dPSI',sp.iloc[:,1].median(),'wilcoxon',stats.wilcoxon(sp.iloc[:,1]))
print('by type')
print(sig.groupby('Splicing_Type').agg(n=('fdr','size'),median_dPSI=(sp.columns[1],'median'),positive=(sp.columns[1],lambda s:(s>0).sum())).to_string())
sir=ir[ir.padj<.05]
print('\nIR events',len(ir),'padj<.05',len(sir),'positive LFC',(sir.log2FoldChange>0).sum(),'negative',(sir.log2FoldChange<0).sum(),'median LFC',sir.log2FoldChange.median())
print('all median LFC',ir.log2FoldChange.median(),'wilcoxon',stats.wilcoxon(ir.log2FoldChange))
print('unique genes significant IR',sir.iloc[:,0].astype(str).str.split('/').str[0].nunique())
# strongest
print('\nTop IR')
print(sir.sort_values('padj').head(10).to_string(index=False))
sp.to_csv('/app/analysis/results/geo_pem_splicing_suppa.csv',index=False)
sir.to_csv('/app/analysis/results/geo_pem_intron_retention_significant.csv',index=False)
