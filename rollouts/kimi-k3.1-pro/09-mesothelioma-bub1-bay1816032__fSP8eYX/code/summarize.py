import pandas as pd,numpy as np,pathlib
from scipy.stats import pearsonr,spearmanr
p=pathlib.Path('/app/analysis/tables')
x=pd.read_csv(p/'depmap_sac_cnv.csv');a=x.loc[x.MPM,'BUB1'].dropna();b=x.loc[~x.MPM,'BUB1'].dropna()
print('MPM quantiles\n',a.quantile([0,.05,.25,.5,.75,.95,1]).to_string())
print('other quantiles\n',b.quantile([0,.05,.25,.5,.75,.95,1]).to_string())
rng=np.random.default_rng(761)
bs=[np.median(rng.choice(a,len(a),replace=True))-np.median(rng.choice(b,len(b),replace=True)) for _ in range(20000)]
print('BUB1 median-diff bootstrap 95% CI',np.quantile(bs,[.025,.975]).tolist())
print('BUB1 effect <0\n',pd.crosstab(x.MPM,x.BUB1<-.7,normalize='index'))
for z in ['median_chr_abslog2','mean_chr_abslog2','frac_chr_absdev']:
 for label,group in [('all',x),('MPM',x[x.MPM]),('other',x[~x.MPM])]:
  s=group[['BUB1',z]].dropna(); print(label,z,'n',len(s),'Pearson r,p',pearsonr(s.BUB1,s[z]))
print('rnaseq panel')
r=pd.read_csv(p/'rnaseq_sac_permutation.csv');print(r.to_string(index=False))
for g in ['BUB1','MAD2L1','SGO1','CDC20','CDKN1A','CCNA2','CCNB1','CCNB2']:
 vals=[]
 for cell in ['H2052','H2452','H28']:
  data=pd.read_csv(p/f'rnaseq_{cell}_deseq2.csv');q=data[data.symbol==g]
  vals.append([cell,*q[['log2FoldChange','pvalue','padj']].iloc[0].to_list()])
 print(g,vals)
# One control evaluation: compare MPM versus others across nine SAC genes, preserving counterfactual comparator genes
comp=pd.read_csv(p/'depmap_sac_comparators.csv')
print('Selectivity SAC comparators\n',comp.to_string(index=False))
# Panel score excluding BUB1 (KO-read transfection artifact reduces its weight in a mechanism score)
rows=[]
for cell in ['H2052','H2452','H28']:
 data=pd.read_csv(p/f'rnaseq_{cell}_deseq2.csv');
 sac=data[data.symbol.isin(['BUB1B','MAD1L1','MAD2L1','TTK','BUB3','CDC20','AURKA','AURKB','PLK1','CENPE','CENPF','NDC80','NUF2','SGO1','SGO2','MAD2L2','TTRO','TPX2','CENPA'])]
 rows.append([cell,len(sac),sac.log2FoldChange.median(),(sac.padj<.05).sum(),(sac.log2FoldChange<0).sum()])
print('No-BUB1 panel direction and gene-level FDR\n',pd.DataFrame(rows,columns=['cell','genes','median_lfc','n_fdr05','n_down']).to_string(index=False))
