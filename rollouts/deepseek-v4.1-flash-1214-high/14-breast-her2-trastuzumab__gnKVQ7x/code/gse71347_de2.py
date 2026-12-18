import glob,os,sys,numpy as np,pandas as pd
sys.path.insert(0,'/app/analysis')
from parse_cel import parse
from scipy import stats
import rdata
meta={}
for block in open('/app/data/GSE71347_samples.txt').read().split('^SAMPLE = ')[1:]:
 gsm=block.splitlines()[0]; meta[gsm]=[l.split(' = ',1)[1] for l in block.splitlines() if l.startswith('!Sample_title = ')][0]
arrs={}
for gsm in meta:
 fs=glob.glob(f'/app/data/geo/71347_cel/{gsm}_*.CEL.gz')
 if fs: arrs[gsm]=parse(fs[0])[2][0]
sel=[g for g in arrs if '24 hrs' in meta[g]]
# Raw probe set values at 1-based flattened indices (Affy CEL order = row major index = 1-based cell index -1)
cdf=rdata.read_rda('/tmp/hgu133plus2cdf/data/hgu133plus2cdf.rda')['hgu133plus2cdf']
probes=list(cdf.keys())
X=np.array([[np.median(arrs[g][cdf[p].values[:,0]-1]) for p in probes] for g in sel])
X=np.log2(X)
si=[i for i,g in enumerate(sel) if 'HER2 siRNA' in meta[g]]; ci=[i for i,g in enumerate(sel) if 'Control siRNA' in meta[g]]
# Welch t by probe
A=X[si]; B=X[ci]; ma=A.mean(0); mb=B.mean(0); va=A.var(0,ddof=1)/len(si); vb=B.var(0,ddof=1)/len(ci); t=(ma-mb)/np.sqrt(va+vb); df=(va+vb)**2/(va**2/(len(si)-1)+vb**2/(len(ci)-1)); p=2*stats.t.sf(abs(t),df)
res=pd.DataFrame({'log2FC':ma-mb,'t':t,'p':p},index=probes)
from statsmodels.stats.multitest import multipletests
res['padj']=multipletests(p[np.isfinite(p)],method='fdr_bh')[1]
print('n samples',len(sel),'K n',len(si),'C n',len(ci))
print('ERBB2 probes:\n',res.loc[['210930_s_at','216836_s_at']].to_string())
print('\nTop down probes KD:\n',res.sort_values('log2FC').head(30).to_string())
print('\nTop up probes KD:\n',res.sort_values('log2FC',ascending=False).head(30).to_string())
print('\nDEG |FC|>0.5 padj<0.05:',((res.padj<.05)&(res.log2FC.abs()>.5)).sum(),'up',((res.padj<.05)&(res.log2FC>.5)).sum(),'down',((res.padj<.05)&(res.log2FC<-.5)).sum())
from sklearn.decomposition import PCA
V=X.var(0); ii=np.argsort(V)[-2000:]; Z=(X[:,ii]-X[:,ii].mean(0))/X[:,ii].std(0); pc=PCA(2).fit(Z); print('\nPCA',pc.explained_variance_ratio_); print(pd.DataFrame(pc.transform(Z),index=sel,columns=['PC1','PC2']).assign(group=['KD' if i in si else 'Ctrl' for i in range(len(sel))]).to_string())
mp={}
for l in open('/app/data/GPL570.soft',errors='ignore'):
 c=l.split('\t')
 if len(c)>11 and c[0].endswith(('_at','_s_at','_a_at','_x_at')): mp[c[0]]=c[10]
res['symbol']=res.index.map(mp)
res.to_csv('/app/analysis/GSE71347_HER2KD_DE.tsv',sep='\t')
