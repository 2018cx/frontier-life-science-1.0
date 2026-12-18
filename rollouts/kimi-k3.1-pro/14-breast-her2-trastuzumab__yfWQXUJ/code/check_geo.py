import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
d=pd.read_csv('/app/data/geo/GSE114082_non-normalized.txt.gz',sep='\t')
d=d[d.SYMBOL.notna()].reset_index(drop=True)
ids=list(range(1,18));cols=[f'{i}_{t}.AVG_Signal' for i in ids for t in ['Pre','Post']]
raw=np.log2(d[cols].to_numpy()+1)
for method in ['log2_quantile','log2_no_quantile']:
 a=raw.copy()
 if method=='log2_quantile':
  mean_sorted=np.sort(a,axis=0).mean(axis=1)
  ranks=np.argsort(np.argsort(a,axis=0),axis=0)
  a=mean_sorted[ranks]
 assert type(a) is np.ndarray
 g=d.SYMBOL.to_numpy();pre=a[:,0::2];post=a[:,1::2]
 gene_pre=pd.DataFrame(pre).groupby(g).mean();gene_post=pd.DataFrame(post).groupby(g).mean()
 delta=gene_post-gene_pre
 rows=[]
 for gene,row in delta.iterrows():
  x=row.to_numpy();tt=stats.ttest_1samp(x,0);w=stats.wilcoxon(x)
  rows.append((gene,len(x),np.mean(x),np.median(x),tt.statistic,tt.pvalue,w.statistic,w.pvalue,int((x<0).sum())))
 res=pd.DataFrame(rows,columns=['SYMBOL','nPatients','mean_log2_delta','median_log2_delta','t','p_ttest','wilcoxon_W','p_wilcoxon','patients_decreased']).set_index('SYMBOL')
 res['fdr_ttest']=multipletests(res.p_ttest,method='fdr_bh')[1]
 res.to_csv('/app/analysis/tables/GSE114082_'+method+'_genes.tsv',sep='\t')
 delta.to_csv('/app/analysis/tables/GSE114082_'+method+'_patient_gene_delta.tsv',sep='\t')
 print('\nMETHOD',method,'genes',len(res),'patients',len(delta.columns),'DE_FDR<.05',sum(res.fdr_ttest<.05))
 for gn in ['MKI67','CCNB1','AURKA','CCND1','ERBB2','EGFR','FOXM1','ESR1','PCNA']:
  if gn in res.index: print(gn,res.loc[gn].to_dict())
 cs=delta.loc[['MKI67','CCNB1','AURKA']].mean().to_numpy()
 print('PROLIFERATION_COMPOSITE','delta_per_patient',cs.tolist(),'mean',cs.mean(),'n_decrease',sum(cs<0),'t_test',stats.ttest_1samp(cs,0),'wilcoxon',stats.wilcoxon(cs))
 rng=np.random.default_rng(1);perm=(rng.choice([-1,1],size=(200000,17))*cs).mean(axis=1)
 print('SIGN_FLIP_PERMUTATION_COMPOSITE_p',(1+np.sum(np.abs(perm)>=np.abs(cs.mean())))/(len(perm)+1))
