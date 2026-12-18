import tarfile,gzip,io,pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
tar=tarfile.open('/app/data/geo/GSE60182_RAW.tar')
dfs=[]
for m in tar.getmembers():
 if '_mRNA_FPKM' in m.name:
  b=tar.extractfile(m).read(); b=gzip.decompress(b)
  d=pd.read_csv(io.BytesIO(b),sep='\t',index_col=0); col=m.name.split('_')[1]; d.columns=[col]; dfs.append(d)
  print(m.name,col,d.shape)
X=pd.concat(dfs,axis=1)
print('\njoined',X.shape,X.columns.tolist())
print('ERBB2 FPKM:\n',X.loc['ERBB2'].to_string())
ctrl=[c for c in X.columns if c.startswith('NC')]; kd=[c for c in X.columns if c.startswith('HER2KD')]
L=np.log2(X+1)
# primary comparison vehicle? Here all same basal; control NC1-3 vs KD1-3
A=L[kd]; B=L[ctrl]
ma=A.mean(axis=1); mb=B.mean(axis=1); va=A.var(axis=1,ddof=1)/len(kd); vb=B.var(axis=1,ddof=1)/len(ctrl); t=(ma-mb)/np.sqrt(va+vb); df=(va+vb)**2/(va**2/(len(kd)-1)+vb**2/(len(ctrl)-1)); p=2*stats.t.sf(np.abs(t),df); padj=multipletests(p[np.isfinite(p)],method='fdr_bh')[1]
res=pd.DataFrame({'log2FC':ma-mb,'t':t,'p':p},index=X.index); res.loc[np.isfinite(p),'padj']=padj
print('\nERBB2 stats:',res.loc['ERBB2'].to_dict())
print('\nTop downregulated HER2 KD:')
print(res.sort_values('t').head(25)[['log2FC','t','padj']].to_string())
print('\nTop upregulated HER2 KD:')
print(res.sort_values('t',ascending=False).head(20)[['log2FC','t','padj']].to_string())
print('\nDEGs |log2FC|>1 & padj<.05:',res[(res.padj<.05)&(res.log2FC.abs()>1)].shape[0],'up',res[(res.padj<.05)&(res.log2FC>1)].shape[0],'down',res[(res.padj<.05)&(res.log2FC<-1)].shape[0])
print('\nERBB2 rank false-positive/rank down:',int((res.sort_values('t').index.get_loc('ERBB2'))+1))
v=L.var(axis=1).nlargest(2000).index; pc=PCA(n_components=2).fit(L.loc[v].T); print('\nPCA var',pc.explained_variance_ratio_); print(pd.DataFrame(pc.transform(L.loc[v].T),index=X.columns,columns=['PC1','PC2']).to_string())
# check genes in HER2/ERBB signaling
for g in ['ERBB2','ERBB3','EGFR','GRB7','STARD3','PGAP3','AKT1','MAPK1','MAPK3','MYC','CCND1','GATA3','ELF3','SPDEF','FOXA1']:
 if g in res.index: print(g,res.loc[g].to_dict(),'FPKM ctrl,kd',X.loc[g,ctrl].mean(),X.loc[g,kd].mean())
res.to_csv('/app/analysis/GSE60182_HER2KD_DE.tsv',sep='\t')
