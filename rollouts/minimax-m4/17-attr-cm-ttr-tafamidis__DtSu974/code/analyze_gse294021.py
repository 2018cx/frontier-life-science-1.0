import pandas as pd,numpy as np,json,re,os
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
# metadata from parsed GEO soft
samples=json.load(open('/app/data/raw/geo/GSE294021_samples.json'))
meta=[]
for s in samples:
 title=s['!Sample_title'][0]
 desc=s.get('!Sample_description',[])
 lib=[d for d in desc if not d.startswith('Library name:')][-1]
 # parse title
 m=re.match(r'(hiPSC-CMs|HUVEC ECs|hiPSC-FBs) day (\d+) incubation (.*?) rep (\d+)',title)
 if not m: print('unparsed',title); continue
 cell,day,trt,rep=m.groups()
 trt=trt.replace(' TTR Fibrils','').replace('TTR Fibrils','').replace(' TTR Fibril','').replace('TTR Fibril','').strip()
 meta.append({'gsm':s['gsm'],'title':title,'library':lib,'cell':cell,'day':int(day),'treatment':trt,'replicate':int(rep)})
meta=pd.DataFrame(meta); print(meta.groupby(['cell','treatment']).size()); print(meta.head())
# counts
cnt=pd.read_csv('/app/data/raw/geo/GSE294021_Raw_counts.tsv.gz',sep='\t',index_col=0)
print('counts',cnt.shape,'columns',len(cnt.columns))
# map columns: use exact library names from metadata, but some header has pooled extras
meta['column']=meta.library.map(lambda x: x if x in cnt.columns else None)
print('mapped',meta.column.notna().sum(),'missing',meta[meta.column.isna()].to_string())
# For p34/p36 columns, metadata library is normal; okay
X=cnt[meta.column.tolist()].T
# remove genes with zero counts all
X=X.loc[:,X.sum(axis=0)>0]
# DESeq2 median-of-ratios size factors
geo=np.exp(np.log(X+1).mean(axis=0)) # not right; use genes positive all samples
pos=(X>0).all(axis=0)
loggeo=np.log(X.loc[:,pos]).mean(axis=1)
size=np.exp(loggeo-np.median(loggeo)); size=size/np.exp(np.mean(np.log(size)))
print('size factors',size.describe())
norm=X.div(size,axis=0)
log=np.log2(norm+1)
# save
norm.to_csv('/app/analysis/tables/GSE294021_normalized_counts.tsv',sep='\t'); meta.to_csv('/app/analysis/tables/GSE294021_metadata.tsv',sep='\t',index=False)
# PCA
pca=PCA(n_components=3,svd_solver='randomized',random_state=0); pcs=pca.fit_transform(log); print('PCA var',pca.explained_variance_ratio_)
pc=pd.DataFrame(pcs,index=log.index,columns=['PC1','PC2','PC3']).join(meta.set_index('column'))
pc.to_csv('/app/analysis/tables/GSE294021_pca.tsv',sep='\t')
print(pc.groupby(['cell','treatment'])[['PC1','PC2','PC3']].mean().to_string())
# differential tests within cell type, each treatment vs neg
res=[]
for cell,dfm in meta.groupby('cell'):
 for trt in ['WT','V122I','V30M']:
  a=dfm[dfm.treatment==trt].column.tolist(); b=dfm[dfm.treatment=='negative control'].column.tolist()
  # ensure 3 each
  ya=log.loc[a].values; yb=log.loc[b].values
  # Welch t per gene
  t,p=stats.ttest_ind(ya,yb,axis=0,equal_var=False,nan_policy='omit')
  lfc=ya.mean(axis=0)-yb.mean(axis=0)
  # BH
  valid=np.isfinite(p)
  q=np.full_like(p,np.nan)
  if valid.sum()>0: q[valid]=multipletests(p[valid],method='fdr_bh')[1]
  for g,l,pp,qq in zip(log.columns,lfc,p,q): res.append({'cell':cell,'treatment':trt,'gene':g,'log2FC_vs_neg':l,'p':pp,'q':qq})
res=pd.DataFrame(res); res.to_csv('/app/analysis/tables/GSE294021_DE_all.tsv',sep='\t',index=False)
print('\nDE summaries')
for (cell,trt),d in res.groupby(['cell','treatment']):
 print(cell,trt,'q<0.05',(d.q<0.05).sum(),'q<0.01',(d.q<0.01).sum(),'absLFC>1 & q<.05',((d.q<.05)&(d.log2FC_vs_neg.abs()>1)).sum())
# top genes
for (cell,trt),d in res.groupby(['cell','treatment']):
 print('\nTOP',cell,trt); print(d.sort_values('p').head(12)[['gene','log2FC_vs_neg','p','q']].to_string(index=False))
# TTR expression
for g in ['ENSG00000118271']:
 if g in log.columns:
  print('\nTTR',g); print(log[g].groupby(meta.set_index('column').cell).describe())
