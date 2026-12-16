import os,re
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from geo_extract import clean
from geo_meta import sample_table
OUT='/app/analysis/tables'; os.makedirs(OUT,exist_ok=True)
meta=clean(sample_table('/app/data/raw/GSE282910_series_matrix.txt.gz'))
meta['sample_num']=meta['title'].str.extract(r'(\d+)$')[0].astype(int)
meta['group']=meta['genotype']
meta['group']=meta['group'].replace({'Control':'Control','Low':'Low','Intermediate':'Intermediate','High':'High'})
meta['ordinal']=meta['group'].map({'Control':0,'Low':1,'Intermediate':2,'High':3})
meta.to_csv(f'{OUT}/GSE282910_metadata.tsv',sep='\t',index=False)
cnt=pd.read_csv('/app/data/raw/GSE282910_raw_counts.csv.gz',index_col=0)
cnt.index=cnt.index.astype(str)
mp=pd.read_csv(f'{OUT}/ensembl_to_symbol.tsv',sep='\t').drop_duplicates('ensembl').set_index('ensembl')['symbol']
cnt['symbol']=cnt.index.map(mp); cnt['symbol']=cnt['symbol'].fillna(pd.Series(cnt.index,index=cnt.index))
num=cnt.drop(columns=['symbol']).groupby(cnt['symbol']).sum()
# columns are numeric sample numbers
num.columns=[str(c) for c in num.columns]
lib=num.sum(axis=0); cpm=num.div(lib,axis=1)*1e6; log=np.log2(cpm+1)
log.to_csv(f'{OUT}/GSE282910_log2cpm.tsv.gz',sep='\t',compression='gzip')
G=['MAPT','MAP2','RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM','SLC17A7','GAD1','PDE5A','PRKG1','GFAP','AIF1','C3','APOE','TREM2','DDIT3','ATF3','JUN','FOS','CASP3','BAX','SOD2','NQO1']
present=[g for g in G if g in log.index]
sel=log.loc[present].T; sel.index=sel.index.astype(int); sel=sel.join(meta.set_index('sample_num')[['gsm','group','ordinal','source']])
sel.to_csv(f'{OUT}/GSE282910_selected.tsv',sep='\t')
print('samples',sel.shape,'groups',sel.group.value_counts().to_dict())
# group tests
out=[]
for g in present:
 vals=[sel[sel.group==k][g].dropna().values for k in ['Control','Low','Intermediate','High']]
 f,p=stats.f_oneway(*vals); kw,pk=stats.kruskal(*vals)
 rho,pr=stats.spearmanr(sel.ordinal,sel[g])
 out.append({'gene':g,'n':len(sel),'means':','.join(f'{v.mean():.4f}' for v in vals),'anova_p':p,'kruskal_p':pk,'spearman_rho_ordinal':rho,'spearman_p':pr})
res=pd.DataFrame(out); res.to_csv(f'{OUT}/GSE282910_group_tests.tsv',sep='\t',index=False)
print(res.to_string(index=False))
# pairwise high vs low/control and AD vs control
for g in ['MAPT','RBFOX3','SNAP25','NEFL','GFAP','C3','PDE5A']:
 print('\n',g)
 for a,b in [('Control','Low'),('Control','Intermediate'),('Control','High'),('Low','High'),('Intermediate','High')]:
  A=sel[sel.group==a][g];B=sel[sel.group==b][g]
  print(a,b,'diff',A.mean()-B.mean(),'welch',stats.ttest_ind(A,B,equal_var=False).pvalue,'mw',stats.mannwhitneyu(A,B).pvalue)
# all-gene trend statistics and MAPT rank
allres=[]
for g in log.index:
 x=sel.index # not used
 vals=log.loc[g]
 # align by sample number
 v=pd.Series(vals.values,index=[int(c) for c in log.columns]).reindex(meta.sample_num).values
 if np.isnan(v).any() or np.std(v)==0: continue
 rho,p=stats.spearmanr(meta.ordinal.values,v)
 allres.append((g,rho,p))
a=pd.DataFrame(allres,columns=['gene','rho','p']).sort_values('p'); a.to_csv(f'{OUT}/GSE282910_all_gene_ordinal.tsv.gz',sep='\t',index=False,compression='gzip')
a['q']=multipletests(a.p,method='fdr_bh')[1]
print('\nMAPT all-gene ordinal rank',a.reset_index(drop=True).index[a.reset_index(drop=True).gene=='MAPT'][0]+1,'of',len(a)); print(a[a.gene=='MAPT'].to_string(index=False))
