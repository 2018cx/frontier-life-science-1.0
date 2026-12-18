# Re-run GSE60182 summarized output and save key files
import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
res=pd.read_csv('/app/analysis/GSE60182_HER2KD_DE.tsv',sep='\t',index_col=0)
print('ERBB2 sig?',res.loc['ERBB2'].to_dict())
# Gene set known cell cycle genes
cc=['AURKA','AURKB','BUB1','BUB1B','CCNA2','CCNB1','CCNE1','CDC20','CDC6','CDK1','CDCA8','CENPE','CENPF','DEPDC1','DLGAP5','KIF11','KIF14','KIF18A','KIF23','MKI67','NCAPG','NUSAP1','PLK1','PRC1','RRM2','TOP2A','TPX2','UBE2C']
x=res.reindex(cc).dropna(); print('cellcycle',len(x),'median log2FC',x.log2FC.median(),'n down',(x.log2FC<0).sum(),'n padj<.05',(x.padj<.05).sum())
print(x.sort_values('log2FC').to_string())
