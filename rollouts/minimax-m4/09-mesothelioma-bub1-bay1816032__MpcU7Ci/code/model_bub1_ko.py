import pandas as pd,numpy as np
import statsmodels.formula.api as smf
from scipy import stats
cells=['H2052','H2452','H28']
# load logcpm and build long sample table
long=[]
for cell in cells:
 d=pd.read_csv(f'/app/analysis/gse292620_{cell}_logcpm.csv',index_col=0)
 for col in d.columns:
  cond='KO' if col.startswith('g5') or col.startswith('g3') else 'control'
  for gene in ['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','SGO1','CDC20','CCNB1','CCNA2','CDKN1A','AURKA','AURKB','PLK1','CENPE','CENPF','NDC80','NUF2','SPC24','SPC25','ZWINT','KNTC1','TTK','PTTG1','ESPL1','PDS5A','PDS5B','MKI67','PCNA','CDK1','CDK2']:
   if gene in d.index: long.append(dict(cell=cell,sample=col,condition=cond,gene=gene,value=d.loc[gene,col]))
long=pd.DataFrame(long)
out=[]
for gene,sub in long.groupby('gene'):
 m=smf.ols('value ~ C(condition, Treatment(reference="control")) + C(cell)',data=sub).fit()
 term=[x for x in m.params.index if 'condition' in x][0]
 out.append(dict(gene=gene,effect_log2CPM=m.params[term],se=m.bse[term],t=m.tvalues[term],p=m.pvalues[term],n=len(sub),r2=m.rsquared))
res=pd.DataFrame(out).sort_values('p'); res.to_csv('/app/analysis/gse292620_ols_gene_effects.csv',index=False)
print(res.to_string(index=False))
# set scores long
sets={'core_SAC_exBUB1':['BUB1B','BUB3','MAD1L1','MAD2L1','MAD2L2','CDC20','TTK','KNTC1','NDC80','NUF2','ZWINT','SPC24','SPC25','CENPE','CENPF','SGO1','SGO2','PDS5A','PDS5B','ESPL1','PTTG1','AURKB','PLK1'],
'chromosome_segregation_exBUB1':['CENPA','CENPB','CENPC','CENPT','CENPU','CENPW','CENPX','CENPJ','KIF11','KIF23','NDC80','NUF2','SPC24','SPC25','ZWINT','KNTC1','TTK','BUB1B','BUB3','MAD1L1','MAD2L1','SGO1','SGO2','PDS5A','PDS5B','ESPL1','PTTG1','CDC20','AURKB','PLK1'],
'proliferation':['MKI67','PCNA','CCNB1','CCNA2','CDK1','CDK2','AURKA','PLK1','CDC20']}
rows=[]
for cell in cells:
 d=pd.read_csv(f'/app/analysis/gse292620_{cell}_logcpm.csv',index_col=0)
 for col in d.columns:
  cond='KO' if col.startswith('g5') or col.startswith('g3') else 'control'
  for name,genes in sets.items():
   genes=[g for g in genes if g in d.index]
   rows.append(dict(cell=cell,sample=col,condition=cond,set=name,score=d.loc[genes,col].mean(),n_genes=len(genes)))
sl=pd.DataFrame(rows)
outs=[]
for name,sub in sl.groupby('set'):
 m=smf.ols('score ~ C(condition, Treatment(reference="control")) + C(cell)',data=sub).fit(); term=[x for x in m.params.index if 'condition' in x][0]
 outs.append(dict(set=name,effect=m.params[term],se=m.bse[term],t=m.tvalues[term],p=m.pvalues[term],n=len(sub),r2=m.rsquared,n_genes=sub.n_genes.iloc[0]))
print('\nSET OLS'); print(pd.DataFrame(outs).to_string(index=False)); pd.DataFrame(outs).to_csv('/app/analysis/gse292620_ols_set_effects.csv',index=False)
