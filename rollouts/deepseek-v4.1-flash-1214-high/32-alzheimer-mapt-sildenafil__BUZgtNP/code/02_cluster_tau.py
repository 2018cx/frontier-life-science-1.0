import numpy as np, pandas as pd, scanpy as sc, anndata as ad
from scipy import sparse
from pathlib import Path
OUT=Path('/app/analysis/out'); OUT.mkdir(exist_ok=True)
X=sparse.load_npz(OUT/'tau_counts_cells_x_genes.npz')
genes=pd.read_csv(OUT/'tau_genes.csv')['gene'].astype(str).values
obs=pd.read_csv(OUT/'tau_obs.csv',index_col=0)
# Stratified sample for unsupervised discovery; all nuclei are assigned later.
rng=np.random.default_rng(17); idx=[]
for s,g in obs.groupby('sample'):
    n=min(len(g),1500); idx.extend(rng.choice(g.index.values,n,replace=False))
idx=np.array(idx); pos=obs.index.get_indexer(idx)
sub=ad.AnnData(X[pos],obs=obs.iloc[pos].copy(),var=pd.DataFrame(index=genes))
sub.var_names_make_unique()
sc.pp.normalize_total(sub,target_sum=1e4); sc.pp.log1p(sub)
sc.pp.highly_variable_genes(sub,n_top_genes=3000,batch_key='sample',flavor='seurat')
sc.tl.pca(sub,n_comps=35,mask_var='highly_variable',random_state=1)
sc.pp.neighbors(sub,n_neighbors=15,n_pcs=30,random_state=1)
sc.tl.leiden(sub,resolution=.7,random_state=1,key_added='cluster')
sub.write_h5ad(OUT/'tau_subset_clustered.h5ad')
# marker summaries
markers=['SLC17A7','SLC17A6','CAMK2A','SATB2','GAD1','GAD2','VIP','LAMP5','GFAP','AQP4','ALDH1L1','SLC1A3','MBP','PLP1','MOG','MOBP','PDGFRA','CSPG4','VCAN','C1QA','C1QB','P2RY12','CX3CR1','CSF1R','CLDN5','PECAM1','VWF','PDGFRB','RGS5','COL1A1','PTPRC','MAPT','STMN2','NEFL']
markers=[g for g in markers if g in sub.var_names]
# Average log normalized expression and detection fraction
res=[]
for cl in sorted(sub.obs.cluster.unique(),key=int):
 m=sub.obs.cluster.values==cl
 row={'cluster':cl,'n':int(m.sum())}
 for g in markers:
  j=sub.var_names.get_loc(g); v=sub.X[m,j]
  row[g]=float(np.asarray(v.mean()))
 res.append(row)
df=pd.DataFrame(res).set_index('cluster'); df.to_csv(OUT/'cluster_marker_means.csv')
print(df.round(2).to_string())
print('\nCLUSTER BY SAMPLE')
print(pd.crosstab(sub.obs.cluster,sub.obs['sample']).to_string())
