import glob,os,numpy as np,pandas as pd,scipy.io,scipy.sparse as sp,anndata as ad,scanpy as sc
base='/app/analysis/data/GSE255460'; out='/app/analysis/results'
qc=pd.read_csv(out+'/GSE255460_cell_qc.tsv.gz',sep='\t').set_index('cell_id')
sel=pd.read_csv(out+'/GSE255460_selected_features.tsv',sep='\t'); ids=sel.id.tolist()
blocks=[]; names=[]
for m in sorted(glob.glob(base+'/*_matrix.mtx.gz')):
 stem=m.replace('_matrix.mtx.gz',''); sample=os.path.basename(stem).split('_',1)[1]
 f=pd.read_csv(stem+'_features.tsv.gz',sep='\t',header=None,names=['id','symbol','type']).set_index('id')
 rowidx=f.index.get_indexer(ids); assert (rowidx>=0).all()
 X=scipy.io.mmread(m).tocsr()[rowidx,:].T.tocsr()
 bar=pd.read_csv(stem+'_barcodes.tsv.gz',header=None)[0].astype(str).values
 cellids=np.array([f'{sample}__{b}' for b in bar]); keep=qc.loc[cellids,'pass_qc'].to_numpy()
 blocks.append(X[keep].astype(np.int32)); names.extend(cellids[keep]); print(sample,blocks[-1].shape,blocks[-1].nnz,flush=True); del X
X=sp.vstack(blocks,format='csr'); del blocks
obs=qc.loc[names].copy(); var=sel.set_index('id').copy()
a=ad.AnnData(X=X,obs=obs,var=var); a.obs_names=names; a.var_names=ids
a.var['symbol']=sel.symbol.values; a.var['is_target']=sel.is_target.values
# full-library normalization from QC totals, not the selected-gene matrix
rows=np.repeat(np.arange(a.n_obs),np.diff(a.X.indptr)); scale=1e4/np.maximum(a.obs.total_counts.to_numpy()[rows],1)
a.layers['log1p_cp10k']=a.X.astype(np.float32).copy(); a.layers['log1p_cp10k'].data=np.log1p(a.layers['log1p_cp10k'].data*scale).astype(np.float32)
a.X=a.layers['log1p_cp10k'].copy(); a.uns['normalization']='log1p(10000*count/full_library_total)'
a.write_h5ad(out+'/GSE255460_selected_raw_and_log.h5ad')
print('assembled',a.shape,'nnz',a.X.nnz,flush=True)
sc.tl.pca(a,n_comps=50,svd_solver='arpack',random_state=20251215)
sc.external.pp.harmony_integrate(a,key='sample',max_iter_harmony=20,verbose=True)
sc.pp.neighbors(a,n_neighbors=30,n_pcs=30,random_state=20251215)
sc.tl.leiden(a,resolution=0.6,random_state=20251215,flavor='igraph',n_iterations=2)
sc.tl.umap(a,random_state=20251215)
a.write_h5ad(out+'/GSE255460_clustered.h5ad')
print('clusters',a.obs.leiden.value_counts().sort_index().to_dict(),flush=True)
print(pd.crosstab(a.obs.leiden,a.obs.sample).to_string())
