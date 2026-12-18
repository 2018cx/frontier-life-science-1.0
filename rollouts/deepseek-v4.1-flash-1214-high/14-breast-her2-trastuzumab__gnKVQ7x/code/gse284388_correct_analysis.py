import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score
x=pd.read_excel('/app/data/geo/GSE284388_counts.xlsx')
cnt=x.iloc[:,7:].apply(pd.to_numeric,errors='coerce').fillna(0); cnt.index=x['SYMBOL'].astype(str).str.upper(); cnt=cnt.loc[~cnt.index.duplicated()]
cols=list(cnt.columns); samples=pd.DataFrame({'group':['Control' if c.startswith('Con') else ('Herceptin' if c.startswith('Her') else 'Biosimilar') for c in cols]},index=cols)
lib=cnt.sum(axis=0); cpm=cnt/lib*1e6; L=np.log2(cpm+1)
def compare(g1,g2):
 a=L.loc[:,g1]; b=L.loc[:,g2]; ma=a.mean(1); mb=b.mean(1); va=a.var(1,ddof=1)/a.shape[1]; vb=b.var(1,ddof=1)/b.shape[1]; t=(ma-mb)/np.sqrt(va+vb); df=(va+vb)**2/(va**2/(a.shape[1]-1)+vb**2/(b.shape[1]-1)); p=2*stats.t.sf(abs(t),df); padj=multipletests(p[np.isfinite(p)],method='fdr_bh')[1]; res=pd.DataFrame({'log2FC':ma-mb,'t':t,'p':p},index=cnt.index); res.loc[np.isfinite(p),'padj']=padj; return res
for g1,g2 in [(samples.group=='Herceptin',samples.group=='Control'),(samples.group=='Biosimilar',samples.group=='Control')]:
 res=compare(g1,g2); print('\ncontrast',samples.index[g1][0],'vs Control n',g1.sum(),g2.sum())
 print('ERBB2',res.loc['ERBB2'].to_dict())
 print('n padj<.05 & |FC|>.5',((res.padj<.05)&(res.log2FC.abs()>.5)).sum(),'n padj<.05',(res.padj<.05).sum())
 print('top down\n',res.sort_values('t').head(15)[['log2FC','t','padj']].to_string())
 print('top up\n',res.sort_values('t',ascending=False).head(15)[['log2FC','t','padj']].to_string())
# concordance Her vs control with biosimilar vs control
rh=compare(samples.group=='Herceptin',samples.group=='Control'); rb=compare(samples.group=='Biosimilar',samples.group=='Control')
print('\nHer vs Bio response correlation all genes',stats.pearsonr(rh.log2FC,rb.log2FC),'top500 spearman',stats.spearmanr(rh.log2FC.reindex(rh.t.abs().nlargest(500).index),rb.log2FC.reindex(rh.t.abs().nlargest(500).index)))
print('Her vs Bio direct contrast',compare(samples.group=='Herceptin',samples.group=='Biosimilar').loc['ERBB2'].to_dict())
# cell cycle marker set
cc=['AURKA','AURKB','BUB1','BUB1B','CCNA2','CCNB1','CCNE1','CDC20','CDC6','CDK1','CDCA8','CENPE','CENPF','DEPDC1','DLGAP5','KIF11','KIF14','KIF18A','KIF23','MKI67','NCAPG','NUSAP1','PLK1','PRC1','RRM2','TOP2A','TPX2','UBE2C']
print('cell cycle Her vs ctrl med logFC',rh.reindex(cc).log2FC.median(),'down n',(rh.reindex(cc).log2FC<0).sum(),'of',len(cc))
# PCA
v=L.var(1).nlargest(2000).index; Z=(L.loc[v].T-L.loc[v].T.mean())/L.loc[v].T.std(); pc=PCA(2).fit_transform(Z); print('\nPCA explained',PCA(2).fit(Z).explained_variance_ratio_); print(pd.DataFrame(pc,index=cols,columns=['PC1','PC2']).assign(group=samples.group).groupby('group')[['PC1','PC2']].mean().to_string())
