import pandas as pd,numpy as np,gzip,csv,os
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
out='/app/analysis/outputs/';m=pd.read_csv('/app/data/GSE97460/metadata.tsv',sep='\t');signatures={};resall=[];design_rows=[]
for plate in ['PF003','FR']:
 d=pd.read_csv(f'/app/data/GSE97460/GSE97460_{plate}.cts.txt.gz',sep='\t',index_col=0)
 if plate=='PF003':
  mm=m[m.file.str.startswith('PF003_',na=False)].set_index('title').reindex(d.columns)
  keep=mm.drug.isin(['Crizotinib','DMSO']);mm=mm[keep.to_numpy()];d=d.loc[:,keep.to_numpy()]
 else:
  mm=m[m.file.str.startswith('FR',na=False)].copy();mm['number']=mm.title.str.extract(r'(\d+)').astype(int)[0];mm=mm.sort_values('number');mm.index=d.columns
 assert not mm.drug.isna().any()
 print(plate,'metadata\n',mm.rename_axis('sample_id').reset_index()[['sample_id','cell','drug','concentration (um)']].to_string(),flush=True)
 lib=d.sum();counts=d[d.sum(axis=1)>=100];l=np.log2((counts+.5)/(lib+.5)*1e6);l=l.loc[l.mean(axis=1)>1];y=mm.drug.eq('Crizotinib').astype(int).to_numpy()
 filt=l.loc[l.std(axis=1,ddof=0)>1e-7]
 print(plate,'library sizes per treatment\n',lib.groupby(mm.drug).describe().to_string(),flush=True)
 print(plate,'count rows',l.shape,'DE genes',filt.shape,'PCA coordinates',PCA(n_components=2).fit_transform(filt.T)[:,0].tolist(),flush=True)
 filt=filt.loc[filt.mean(axis=1)>1]
 bet=[];ps=[]
 for gene,row in filt.iterrows():
  a=row.values[y==1];b=row.values[y==0];tt=stats.ttest_ind(a,b,equal_var=False);bet.append(a.mean()-b.mean());ps.append(tt.pvalue)
 res=pd.DataFrame({'gene':filt.index,'log2FC':bet,'p':ps});res['q']=multipletests(res.p,method='fdr_bh',alpha=.05)[1];res=res.sort_values('p');res.to_csv(out+plate+'_crizotinib_vs_DMSO.tsv',sep='\t',index=False)
 print(plate,'DE q<.05',sum(res.q<.05),'DE q<.1',sum(res.q<.1),flush=True);print(res[res.gene.isin(['GLS','GLUL','GFAP','MET','ALK'])].to_string(index=False),flush=True);print(res.head(20).to_string(index=False),flush=True)
 resall.append((plate,res));signatures[plate]=res.set_index('gene').log2FC
 x=l.where(mm.drug.eq('Crizotinib').values,0).T if False else None
# U87 single well exploratory expression effect effect relative to 2 DMSO controls no conventional p
for plate in ['U87PS1A','U87PS1B']:
 path=f'/app/data/GSE97460/GSE97460_{plate}.cts.txt.gz' if isinstance(m,pd.DataFrame) else None
 if False:print(path)
 for candidate in [f'/app/data/GSE97460/GSE97460_{plate}.cts.txt.gz',f'/app/data/GSE97460/{plate}.cts.txt.gz']:
  if os.path.exists(candidate):path=candidate
 d=pd.read_csv(path,sep='\t',index_col=0);mm=m[m.file.str.startswith(plate+'_',na=False)].set_index('title').reindex(d.columns)
 l=np.log2((d+.5)/(d.sum()+.5)*1e6);fc=l.sub(l.loc[:,mm.drug=='DMSO'].mean(axis=1),axis=0)
 fc.to_csv(out+plate+'_logCPM_foldchanges.tsv',sep='\t',compression='gzip');mm.to_csv(out+plate+'_labelled_samples.tsv',sep='\t')
 print(plate,'crizotinib GLS effect log2CPM',fc.loc['GLS',mm.drug=='Crizotinib'].to_dict(),'DMSO means',l.loc['GLS',mm.drug=='DMSO'].to_dict(),flush=True)
 print(plate,'relative effect GLS highs',fc.loc['GLS'].sort_values().describe().to_dict(),'criz_rank',int(fc.loc['GLS'].rank().loc[mm.drug=='Crizotinib'].iloc[0]),flush=True)
