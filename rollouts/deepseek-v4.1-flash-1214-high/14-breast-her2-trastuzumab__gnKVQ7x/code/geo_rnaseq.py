import pandas as pd, numpy as np, os, glob, tarfile, gzip, io
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score
out={}
# --- GSE284388 SKBR3 Herceptin vs control ---
x=pd.read_excel('/app/data/geo/GSE284388_counts.xlsx')
sym=x['SYMBOL'].astype(str).str.upper()
# collapse duplicate symbols by summing counts
cnt=x.iloc[:,7:].apply(pd.to_numeric,errors='coerce').fillna(0)
cols=list(cnt.columns)
cnt.index=sym
cnt=cnt.loc[~cnt.index.duplicated(keep='first')]
print('GSE284388 sample columns:',cols)
print('ERBB2 positions:',[(c,float(cnt.loc['ERBB2',c])) for c in cols])
samples=pd.DataFrame([(c,'Control' if c.startswith('Con') else ('Herceptin' if c.startswith('Her') else 'Biosimilar')) for c in cols],columns=['sample','group']).set_index('sample')
print(samples.groupby('group').size())
def deseqwise(C,groups):
 C=C+0.5; lib=C.sum(axis=0); norm=C/lib*lib.median(); L=np.log2(norm+1)
 rows=[]
 for g in sorted(groups.unique()):
  if g==sorted(groups.unique())[0]: continue
  a=L.loc[:,groups==g]; b=L.loc[:,groups!=g]
  # scipy doesn't return per row; do vectorized manually
  ma=a.mean(axis=1); mb=b.mean(axis=1); va=a.var(axis=1,ddof=1)/a.shape[1]; vb=b.var(axis=1,ddof=1)/b.shape[1]
  se=np.sqrt(va+vb); t=(ma-mb)/se; df=(va+vb)**2/(va**2/(a.shape[1]-1)+vb**2/(b.shape[1]-1)); p=2*stats.t.sf(np.abs(t),df)
  xlogfc=np.log2((a.mean(axis=1)+.1)/(b.mean(axis=1)+.1))
  padj=multipletests(p[np.isfinite(p)],method='fdr_bh')[1]
  res=pd.DataFrame({'contrast_log2FC':xlogfc,'log2FC_t2':ma-mb,'t':t,'p':p},index=C.index); res.loc[np.isfinite(p),'padj']=padj
  rows.append(res.sort_values('t'))
  print('\n',g,'vs others: n',a.shape[1],b.shape[1],'top up:\n',res.sort_values('t',ascending=False).head(10)[['contrast_log2FC','t','padj']].to_string(),'\ntop down:\n',res.sort_values('t').head(10)[['contrast_log2FC','t','padj']].to_string())
  print('ERBB2:',res.loc['ERBB2'].to_dict())
  print('DEG padj<0.05&|log2FC|>1:',((res.padj<0.05)&(res.contrast_log2FC.abs()>1)).sum())
  print('GSEA-like Her vs ctrl: ERBB2 rank',int((res.sort_values('t',ascending=False).index.get_loc('ERBB2'))+1),'of',len(res))
 return L,res
L,res=deseqwise(cnt,samples.group)
# PC on most variable genes using log2 normalized
v=L.var(axis=1).nlargest(2000).index; pc=PCA(n_components=2).fit(L.loc[v].T); print('\nGSE284388 PCA explained',pc.explained_variance_ratio_); print(pd.DataFrame(pc.transform(L.loc[v].T),index=cols,columns=['PC1','PC2']).assign(group=samples.group).groupby('group')[['PC1','PC2']].mean().to_string())
# Her vs biosimilar
a=L.loc[:,samples.group=='Herceptin']; b=L.loc[:,samples.group=='Biosimilar']; ma=a.mean(axis=1); mb=b.mean(axis=1); va=a.var(axis=1,ddof=1)/a.shape[1]; vb=b.var(axis=1,ddof=1)/b.shape[1]; t=(ma-mb)/np.sqrt(va+vb); p=2*stats.t.sf(np.abs(t),a.shape[1]+b.shape[1]-2); print('Her vs biosimilar corr of group means',np.corrcoef((L.loc[:,samples.group=='Herceptin'].mean(axis=1)),(L.loc[:,samples.group=='Control'].mean(axis=1)))[0,1], 'max |t|',np.max(np.abs(t[np.isfinite(t)])))
# --- GSE55005 ---
for f in glob.glob('/app/data/geo/GSE55005*.xls'):
 d=pd.read_excel(f,header=0,index_col=0)
 print('\n',os.path.basename(f),d.shape,d.columns.tolist())
 if 'ERBB2' in d.index: print('ERBB2:',d.loc['ERBB2'].to_dict(),'log2 ratio',np.log2((d.loc['ERBB2'].iloc[1]+1)/(d.loc['ERBB2'].iloc[0]+1)))
 print('all genes log2 ratio treated/control median',np.median(np.log2((d.iloc[:,1]+1)/(d.iloc[:,0]+1))),'n>1.5x',((((d.iloc[:,1]+1)/(d.iloc[:,0]+1))>1.5).sum()))
# --- GSE60182 HER2 knockdown BT474 RNAseq ---
tar=tarfile.open('/app/data/geo/GSE60182_RAW.tar')
members=[m for m in tar.getmembers() if '_mRNA_FPKM' in m.name]
dfs={}
for m in members:
 f=tar.extractfile(m); d=pd.read_csv(f,sep='\t'); cols=d.columns.tolist(); print('\nGSE60182',m.name,d.shape,cols)
 # find symbol and fpkm
 print(d.head(2).to_string())
 break
