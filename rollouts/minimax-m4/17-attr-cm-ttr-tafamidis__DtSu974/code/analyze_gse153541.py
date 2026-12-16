import pandas as pd,numpy as np,re
from scipy import stats
meta=pd.read_csv('/app/data/raw/geo/GSE153541_cell_metadata.txt.gz',sep='\t')
cnt=pd.read_csv('/app/data/raw/geo/GSE153541_raw_star_counts_trimmed.txt.gz',sep='\t',index_col=0)
print('counts',cnt.shape,'meta',meta.shape,'overlap',len(set(meta.cell_id)&set(cnt.columns)))
# remove STAR summary rows
cnt=cnt.loc[~cnt.index.str.startswith('N_')]
# align
cells=[c for c in meta.cell_id if c in cnt.columns]; meta=meta[meta.cell_id.isin(cells)].set_index('cell_id'); X=cnt[cells].T
# condition pseudo-bulk
pb=X.groupby(meta.condition).sum()
lib=pb.sum(axis=1); cpm=pb.div(lib,axis=0)*1e6; logcpm=np.log2(cpm+1)
print('pseudobulk',pb.shape,lib.to_dict())
# map selected genes via Ensembl IDs known / query later
for gid in ['ENSG00000118271','ENSG00000044574','ENSG00000167004','ENSG00000155660','ENSG00000148773','ENSG00000128272','ENSG00000133106','ENSG00000104415','ENSG00000118523','ENSG00000102265','ENSG00000125730','ENSG00000135919','ENSG00000111341']:
 if gid in X.columns:
  a=X.loc[meta.condition[meta.condition=='UNCOR'].index,gid]; b=X.loc[meta.condition[meta.condition=='COR'].index,gid]
  print(gid,'UNCOR mean',a.mean(),'COR mean',b.mean(),'pseudobulk CPM',cpm.loc['UNCOR',gid],cpm.loc['COR',gid],'log2FC',logcpm.loc['UNCOR',gid]-logcpm.loc['COR',gid],'cell Wilcoxon p',stats.mannwhitneyu(a,b).pvalue)
# top genes by pseudobulk logFC (not inferential)
lfc=logcpm.loc['UNCOR']-logcpm.loc['COR']; top=lfc.abs().sort_values(ascending=False).head(30)
print('\nTop absolute pseudo-bulk log2FC genes'); print(pd.DataFrame({'UNCOR_cpm':cpm.loc['UNCOR',top.index],'COR_cpm':cpm.loc['COR',top.index],'log2FC':lfc[top.index]}).to_string())
# save
logcpm.to_csv('/app/analysis/tables/GSE153541_pseudobulk_logcpm.tsv',sep='\t'); lfc.to_csv('/app/analysis/tables/GSE153541_pseudobulk_log2FC.tsv',sep='\t')
