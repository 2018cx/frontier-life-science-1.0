import anndata as ad,numpy as np,pandas as pd,scipy.sparse as sp,scanpy as sc
from sklearn.neighbors import NearestNeighbors
from umap.umap_ import fuzzy_simplicial_set
a=ad.read_h5ad('/app/analysis/results/GSE255460_clustered_subsample.h5ad'); b=a[a.obs['leiden']=='8'].copy()
sc.tl.pca(b,n_comps=20,svd_solver='arpack',random_state=20251215)
X=np.asarray(b.obsm['X_pca'],dtype=np.float32); k=15; n=b.n_obs
nn=NearestNeighbors(n_neighbors=k,n_jobs=6).fit(X); dist,idx=nn.kneighbors(X)
conn,_,_=fuzzy_simplicial_set(X,n_neighbors=k,random_state=20251215,metric='euclidean',knn_indices=idx,knn_dists=dist,set_op_mix_ratio=1.0,local_connectivity=1.0)
b.obsp['connectivities']=sp.csr_matrix(conn); b.obsp['distances']=sp.csr_matrix((dist.ravel(),(np.repeat(np.arange(n),k),idx.ravel())),shape=(n,n)); b.uns['neighbors']={'connectivities_key':'connectivities','distances_key':'distances','params':{'n_neighbors':k,'method':'sklearn_knn+umap_fuzzy'}}
sc.tl.leiden(b,resolution=1.0,random_state=20251215,flavor='igraph',n_iterations=2,key_added='subcluster')
symbols=b.var['symbol'].astype(str).values; idxs={s:i for i,s in enumerate(symbols)}
markers=['CTSS','LST1','TYROBP','FCER1G','CTSD','C1QA','C1QB','C1QC','CD68','CD3D','CD3E','IL7R','CD79A','MS4A1','IGKC','JCHAIN','MZB1','PECAM1','VWF','EMCN','KDR','RGS5','CSPG4','MCAM','ACTA2','TPSAB1','CPA3','KIT','HBB','COL1A1','DCN','LUM','COL2A1','ACAN','COMP']
rows=[]
for cl,g in b.obs.groupby('subcluster',observed=True):
 r={'subcluster':cl,'n':len(g)}
 for m in markers:
  if m in idxs:r[m]=np.asarray(b[g.index,idxs[m]].X.toarray()).ravel().mean()
 rows.append(r)
t=pd.DataFrame(rows).set_index('subcluster'); pd.set_option('display.width',300); pd.set_option('display.max_columns',100)
print(t.round(2).to_string()); t.to_csv('/app/analysis/results/GSE255460_cluster8_subcluster_markers.tsv',sep='\t')
print('\nsubcluster x sample'); print(pd.crosstab(b.obs['subcluster'],b.obs['sample'].astype(str)).to_string())
print('\nsubcluster x condition'); print(pd.crosstab(b.obs['subcluster'],b.obs['condition']).to_string())
b.write_h5ad('/app/analysis/results/GSE255460_cluster8_subclustered.h5ad')
