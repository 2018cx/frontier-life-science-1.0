import pandas as pd,numpy as np
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
cnt=pd.read_csv('/app/data/raw/geo/GSE175917_raw_counts.txt.gz',sep='\t',index_col=0)
print(cnt.shape,cnt.columns.tolist())
meta=pd.DataFrame({'sample':cnt.columns,'condition':['control']*3+['TTR']*3}).set_index('sample')
c=cnt.T; c=c.loc[:,c.sum(axis=0)>=10]
d=DeseqDataSet(counts=c,metadata=meta,design='~condition',quiet=True); d.deseq2(); st=DeseqStats(d,contrast=['condition','TTR','control'],quiet=True); st.summary(); r=st.results_df.copy();r['gene']=r.index;r=r.reset_index(drop=True);r.to_csv('/app/analysis/tables/GSE175917_deseq_TTR_vs_control.tsv',sep='\t',index=False)
print('padj<.05',(r.padj<.05).sum(),'absLFC>1&padj<.05',((r.padj<.05)&(r.log2FoldChange.abs()>1)).sum())
print(r.sort_values('pvalue').head(20).to_string(index=False))
