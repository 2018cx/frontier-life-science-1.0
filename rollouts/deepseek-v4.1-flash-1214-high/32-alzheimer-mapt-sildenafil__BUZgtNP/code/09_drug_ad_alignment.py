import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import spearmanr
OUT='/app/analysis/out/'
# AD progression slope: excitatory-neuron pseudobulk, regions summed within donor.
X=sparse.load_npz(OUT+'tau_counts_cells_x_genes.npz'); obs=pd.read_csv(OUT+'tau_obs_labeled.csv',index_col=0); genes=pd.read_csv(OUT+'tau_genes.csv')['gene'].astype(str).values
d=obs[obs.celltype=='excitatory_neuron']; keys=d.donor.astype(str).values; un,iv=np.unique(keys,return_inverse=True); G=sparse.csr_matrix((np.ones(len(d)),(iv,np.arange(len(d)))),shape=(len(un),len(d))); S=G@X[obs.index.get_indexer(d.index)]
den=np.asarray(S.sum(1)).ravel(); lc=np.log2(S.multiply(1e6/den[:,None]).toarray()+0.1); braak=d.groupby('donor').first().loc[[int(x) for x in un]].braak.values.astype(float); b=braak-braak.mean(); adslope=(b[:,None]*(lc-lc.mean(0))).sum(0)/(b@b)
# Drug slopes and symbols from raw RNA-seq analysis output.
drug=pd.read_csv(OUT+'sildenafil_dose_genes.csv')
# Collapse duplicate symbols (the prior screen excluded duplicates, so names are unique).
ad=pd.DataFrame({'symbol':genes,'ad_slope':adslope}); ad=ad.groupby('symbol',as_index=False).ad_slope.mean()
m=pd.merge(drug[['symbol','slope_log2CPM_per10uM','p','fdr']],ad,on='symbol')
# Require both datasets to have the gene represented; use all 10,000+ measured genes.
rho,p=spearmanr(m.slope_log2CPM_per10uM,m.ad_slope)
# Gene-label permutation calibration.
rng=np.random.default_rng(7); null=[]
a=m.slope_log2CPM_per10uM.values; bvals=m.ad_slope.values
for i in range(9999):
 perm=rng.permutation(bvals); null.append(np.corrcoef(pd.Series(a).rank(),pd.Series(perm).rank())[0,1])
print('overlap genes',len(m),'drug-response vs AD-Braak slope Spearman rho',rho,'permutation p',(1+np.sum(np.abs(null)>=abs(rho)))/(len(null)+1))
print('\nSelected genes slopes: drug log2CPM per 10uM; AD log2CPM per Braak stage')
print(m[m.symbol.isin(['MAPT','PDE5A','NEFL','NEFM','STMN2','SYN1','SNAP25','GSK3B','CDK5','DYRK1A','DDIT3','ATF5','HSPA1A','GFAP'])].round(4).to_string(index=False))
# Top drug-responsive genes: do they move with or against AD progression?
sig=m[m.fdr<0.05]
print('\nFDR<0.05 drug genes',len(sig),'median AD slope',sig.ad_slope.median(),'same direction',np.mean(np.sign(sig.slope_log2CPM_per10uM)==np.sign(sig.ad_slope)))
m.to_csv(OUT+'drug_ad_slope_alignment.csv',index=False)
