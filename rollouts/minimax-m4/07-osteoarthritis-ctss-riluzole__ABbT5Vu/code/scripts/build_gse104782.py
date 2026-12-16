import pandas as pd, numpy as np, glob, os, anndata as ad, scipy.sparse as sp
base='/app/analysis/data/GSE104782'; mats=[]; metas=[]
for f in sorted(glob.glob(base+'/*TPM.txt.gz')):
 d=pd.read_csv(f,sep='\t').set_index('Gene')
 mats.append(d)
 cells=list(d.columns)
 m=pd.DataFrame({'cell':cells,'file':os.path.basename(f)})
 m['donor']=m.cell.str.extract(r'^(OA\d+)')[0]
 m['stage']=m.cell.str.extract(r'_(S\d+)\.')[0].str[1:].astype(int)
 metas.append(m)
genes=mats[0].index
print('all gene indices identical',all(x.index.equals(genes) for x in mats),'genes',len(genes),'duplicate genes',genes.duplicated().sum())
X=np.concatenate([x.to_numpy().T for x in mats],axis=0)
meta=pd.concat(metas,ignore_index=True)
adata=ad.AnnData(X=sp.csr_matrix(X),obs=meta.set_index('cell'),var=pd.DataFrame(index=genes))
adata.var_names_make_unique()
adata.var['mt']=adata.var_names.str.startswith('MT-')
adata.obs['total_tpm']=np.asarray(adata.X.sum(axis=1)).ravel()
adata.obs['n_genes']=np.asarray((adata.X>0).sum(axis=1)).ravel()
adata.obs['pct_mt']=np.asarray(adata[:,adata.var.mt].X.sum(axis=1)).ravel()/adata.obs.total_tpm*100
print(adata.obs[['total_tpm','n_genes','pct_mt']].describe(percentiles=[.01,.05,.25,.5,.75,.95,.99]).to_string())
print('\nquantiles by stage')
print(adata.obs.groupby('stage')[['total_tpm','n_genes','pct_mt']].median().to_string())
print('\ncounts standard thresholds')
for ng in [200,300,500,1000]:
 for mt in [10,15,20,25]:
  print(ng,mt,int(((adata.obs.n_genes>=ng)&(adata.obs.pct_mt<mt)).sum()))
adata.write_h5ad('/app/analysis/results/GSE104782_tpm.h5ad')
