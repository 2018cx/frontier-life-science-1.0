import pandas as pd,numpy as np,re
from scipy import stats
from statsmodels.stats.multitest import multipletests
f='/app/analysis/raw/GSE120596_Gene_quant.txt.gz'
d=pd.read_csv(f,sep='\t')
genes=['PTGS1','PTGS2','PTGES','PTGER1','PTGER2','PTGER3','PTGER4']
x=d[d.geneSymbol.isin(genes)].set_index('geneSymbol').drop(columns=['geneID']).T
meta=x.index.to_frame(index=False,name='column')
meta['response_group']=meta.column.str.split('.').str[0]
meta['subject']=meta.column.str.split('.').str[1]
meta['time']=meta.column.str.split('.').str[2]
meta['treatment']=np.where(meta.response_group=='Placebo','placebo','ibuprofen')
meta.to_csv('/app/analysis/out/gse120596_sample_metadata.csv',index=False)
rows=[]
for g in genes:
 for t in ['post-surgery_1','post-surgery_2']:
  base=x[g].loc[(meta.time=='baseline').to_numpy()]; base.index=meta.loc[meta.time=='baseline','subject'].values
  post=x[g].loc[(meta.time==t).to_numpy()]; post.index=meta.loc[meta.time==t,'subject'].values
  common=base.index.intersection(post.index)
  delta=np.log2(post.loc[common]+1)-np.log2(base.loc[common]+1)
  tr=meta.drop_duplicates('subject').set_index('subject').loc[common,'treatment']
  a=delta[tr=='ibuprofen']; b=delta[tr=='placebo']
  tstat,p=stats.ttest_ind(a,b,equal_var=False)
  rows.append({'gene':g,'time':t,'n_ibuprofen_pairs':len(a),'n_placebo_pairs':len(b),'mean_log2_change_ibuprofen':a.mean(),'mean_log2_change_placebo':b.mean(),'difference_ibuprofen_minus_placebo':a.mean()-b.mean(),'Welch_t':tstat,'p':p})
out=pd.DataFrame(rows); out['FDR']=multipletests(out.p,method='fdr_bh')[1]
out.to_csv('/app/analysis/out/gse120596_target_changes.csv',index=False)
print(out.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
