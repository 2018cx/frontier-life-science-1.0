import anndata as ad,numpy as np,pandas as pd,scipy.sparse as sp,scanpy as sc
from sklearn.neighbors import NearestNeighbors
from umap.umap_ import fuzzy_simplicial_set
import umap
p='/app/analysis/results/GSE255460_clustered_subsample_pre_neighbors.h5ad'; a=ad.read_h5ad(p)
X=np.asarray(a.obsm['X_pca_harmony'],dtype=np.float32); n=a.n_obs; k=30
nn=NearestNeighbors(n_neighbors=k,metric='euclidean',n_jobs=6).fit(X); dist,idx=nn.kneighbors(X)
conn,_,_=fuzzy_simplicial_set(X,n_neighbors=k,random_state=20251215,metric='euclidean',knn_indices=idx,knn_dists=dist,set_op_mix_ratio=1.0,local_connectivity=1.0)
conn=sp.csr_matrix(conn); conn.eliminate_zeros()
rows=np.repeat(np.arange(n),k); dm=sp.csr_matrix((dist.ravel(),(rows,idx.ravel())),shape=(n,n)); dm.eliminate_zeros()
a.obsp['connectivities']=conn; a.obsp['distances']=dm
a.uns['neighbors']={'connectivities_key':'connectivities','distances_key':'distances','params':{'n_neighbors':k,'method':'sklearn_knn+umap_fuzzy','metric':'euclidean','random_state':20251215}}
sc.tl.leiden(a,resolution=0.6,random_state=20251215,flavor='igraph',n_iterations=2)
# UMAP for visualization only
U=umap.UMAP(n_neighbors=k,min_dist=0.3,n_components=2,random_state=20251215,n_jobs=6).fit_transform(X)
a.obsm['X_umap']=U
a.write_h5ad('/app/analysis/results/GSE255460_clustered_subsample.h5ad')
print('clusters',a.obs.leiden.value_counts().sort_index().to_dict())
print(pd.crosstab(a.obs.leiden,a.obs.sample).to_string())
