import glob,os,numpy as np,pandas as pd,scipy.io,scipy.sparse as sp,anndata as ad,scanpy as sc
base='/app/analysis/data/GSE255460'; out='/app/analysis/results'; rng=np.random.default_rng(20251215)
qc=pd.read_csv(out+'/GSE255460_cell_qc.tsv.gz',sep='\t').set_index('cell_id')
allsel=pd.read_csv(out+'/GSE255460_selected_features.tsv',sep='\t')
targets=allsel[allsel.is_target].copy(); hvg=allsel[~allsel.is_target].sort_values('global_log_variance',ascending=False).head(3000)
sel=pd.concat([hvg,targets],ignore_index=True); ids=sel.id.tolist(); target_ids=targets.id.tolist(); target_pos=[ids.index(i) for i in target_ids]
sel.to_csv(out+'/GSE255460_cluster_features.tsv',sep='\t',index=False)
cluster_blocks=[]; cluster_names=[]; target_blocks=[]; target_names=[]
for m in sorted(glob.glob(base+'/*_matrix.mtx.gz')):
 stem=m.replace('_matrix.mtx.gz',''); sample=os.path.basename(stem).split('_',1)[1]
 f=pd.read_csv(stem+'_features.tsv.gz',sep='\t',header=None,names=['id','symbol','type']).set_index('id'); rowidx=f.index.get_indexer(ids); assert (rowidx>=0).all()
 X=scipy.io.mmread(m).tocsr()[rowidx,:].T.tocsr()
 bar=pd.read_csv(stem+'_barcodes.tsv.gz',header=None)[0].astype(str).values; cellids=np.array([f'{sample}__{b}' for b in bar]); keep=qc.loc[cellids,'pass_qc'].to_numpy()
 target_blocks.append(X[keep][:,target_pos].astype(np.int32)); target_names.extend(cellids[keep])
 idx=np.flatnonzero(keep); chosen=rng.choice(idx,size=min(2500,len(idx)),replace=False); chosen.sort()
 cluster_blocks.append(X[chosen].astype(np.int32)); cluster_names.extend(cellids[chosen])
 print(sample,'target',target_blocks[-1].shape,'cluster',cluster_blocks[-1].shape,flush=True); del X
Xt=sp.vstack(target_blocks,format='csr'); del target_blocks
at=ad.AnnData(X=Xt,obs=qc.loc[target_names].copy(),var=targets.set_index('id').copy()); at.obs_names=target_names; at.var_names=target_ids; at.var['symbol']=targets.symbol.values
at.write_h5ad(out+'/GSE255460_allcells_target_counts.h5ad')
print('all-cell target matrix',at.shape,'nnz',at.X.nnz,flush=True)
Xc=sp.vstack(cluster_blocks,format='csr'); del cluster_blocks
a=ad.AnnData(X=Xc,obs=qc.loc[cluster_names].copy(),var=sel.set_index('id').copy()); a.obs_names=cluster_names; a.var_names=ids; a.var['symbol']=sel.symbol.values
rows=np.repeat(np.arange(a.n_obs),np.diff(a.X.indptr)); scale=1e4/np.maximum(a.obs.total_counts.to_numpy()[rows],1)
a.X=a.X.astype(np.float32); a.X.data=np.log1p(a.X.data*scale).astype(np.float32); a.uns['normalization']='log1p(10000*count/full_library_total)'
print('cluster matrix',a.shape,'nnz',a.X.nnz,flush=True)
sc.tl.pca(a,n_comps=40,svd_solver='arpack',random_state=20251215)
import harmonypy as hm
ho=hm.run_harmony(a.obsm['X_pca'],a.obs,'sample',max_iter_harmony=20,verbose=True)
assert ho.Z_corr.shape==a.obsm['X_pca'].shape,(ho.Z_corr.shape,a.obsm['X_pca'].shape)
a.obsm['X_pca_harmony']=np.asarray(ho.Z_corr)
a.write_h5ad(out+'/GSE255460_clustered_subsample_pre_neighbors.h5ad')
sc.pp.neighbors(a,n_neighbors=30,n_pcs=30,random_state=20251215)
sc.tl.leiden(a,resolution=0.6,random_state=20251215,flavor='igraph',n_iterations=2)
sc.tl.umap(a,random_state=20251215)
a.write_h5ad(out+'/GSE255460_clustered_subsample.h5ad')
print('clusters',a.obs.leiden.value_counts().sort_index().to_dict(),flush=True)
print(pd.crosstab(a.obs.leiden,a.obs.sample).to_string())
