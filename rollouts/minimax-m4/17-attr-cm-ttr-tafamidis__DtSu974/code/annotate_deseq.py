import pandas as pd
res=pd.read_csv('/app/analysis/tables/GSE294021_deseq_all.tsv',sep='\t')
mp=pd.read_csv('/app/analysis/tables/ensembl_gene_map_top.tsv',sep='\t')
r=res.merge(mp[['gene','symbol','description']],on='gene',how='left')
r.to_csv('/app/analysis/tables/GSE294021_deseq_annotated_top.tsv',sep='\t',index=False)
for (cell,trt),d in r.groupby(['cell','treatment']):
 print('\n',cell,trt)
 print(d.sort_values('pvalue').head(20)[['gene','symbol','log2FoldChange','pvalue','padj']].to_string(index=False))
