import pandas as pd,numpy as np,os,json
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
import statsmodels.api as sm
meta=pd.read_csv('/app/data/GSE97460/metadata.tsv',sep='\t')
meta['file_stem']=meta['file'].str.split('_',n=1).str[0];meta['key']=meta['title']
records=[];params=[]
for key in ['U87PS1A','U87PS1B','U87PS4A','U87PS4B','PE098-A2']:
 fn=f'/app/data/GSE97460/GSE97460_{key}.cts.txt.gz'
 if not os.path.exists(fn):fn=f'/app/data/GSE97460/GSE97460_{key.rsplit("-",1)[-1]}.cts.txt.gz'
 d=pd.read_csv(fn,sep='\t',index_col=0)
 m=meta[meta.file_stem==key].set_index('key').reindex(d.columns)
 print('\nEXPERIMENT',key,d.shape,'metadata missing',m.drug.isna().sum(),flush=True)
 print(m[['drug','concentration (um)']].to_string(),flush=True)
 lib=d.sum(axis=0);log=np.log2((d+0.5)/(lib+0.5)*1e6)
 print('library sizes\n',lib.groupby(m.drug).agg(['min','median','max','count']).to_string(),flush=True)
 # Add intuitive plate / treatment specificity. U87PS1 screen comparator DMSO and DMSO effects on other drugs.
 if m.drug.isna().any():continue
 drugcount=m.drug.value_counts();print('value_counts',drugcount.to_string(),flush=True)
 print('targets_log2CPM\n',log.loc[log.index.isin(['GLS','GLUL','GFAP','SLC1A2','MET','ALK'])].T.assign(drug=m.drug).groupby('drug').mean().T.to_string(),flush=True)
 for drug in drugcount.index:
  if drug=='DMSO' or drugcount[drug]<3 or drugcount['DMSO']<3:continue
  test=m.drug.isin([drug,'DMSO']);yy=np.log2(d.loc[d.sum(axis=1)>=40].add(.5).div(lib[test]+.5).T*1e6).T
  gene_rows=[]
  for gene in yy.index:
   res=sm.OLS(yy.loc[gene].values,sm.add_constant((m.loc[test,'drug']==drug).astype(int))).fit();gene_rows.append([gene,res.params[1],res.pvalues[1]])
  result=pd.DataFrame(gene_rows,columns=['gene','log2FC','p']);result['q']=multipletests(result.p,method='fdr_bh')[1]
  result.to_csv(f'/app/analysis/outputs/{key}_{drug.replace(" ","_")}_vs_DMSO.tsv',sep='\t',index=False)
  print('CONTRAST',key,drug,'n',test.sum(),'number q<0.05',sum(result.q<0.05),flush=True);print(result[result.gene.isin(['GLS','GLUL','GFAP','SLC1A2','MET','ALK'])].to_string(index=False),flush=True)
  print('top20\n',result.sort_values('p').head(20).to_string(index=False),flush=True)
