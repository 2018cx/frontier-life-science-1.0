import glob, os, re, json
import h5py, numpy as np, pandas as pd
from scipy import sparse
from pathlib import Path

DATA=Path('/app/analysis/data/GSE147528')
OUT=Path('/app/analysis/out'); OUT.mkdir(parents=True,exist_ok=True)
files=sorted(DATA.glob('*raw_gene_bc_matrices_h5.h5'))

def read10x(path):
    with h5py.File(path,'r') as f:
        g=f['GRCh38-1.2.0_premrna']
        X=sparse.csr_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=tuple(g['shape'][:][::-1])).tocsr()
        genes=np.array([x.decode() for x in g['gene_names'][:]],dtype=object)
        barcodes=np.array([x.decode() for x in g['barcodes'][:]],dtype=object)
    return X,genes,barcodes

# Inspect each sample and retain well-supported nuclei using count/feature thresholds.
rows=[]; kept=[]
for p in files:
    X,genes,barcodes=read10x(p)
    total=np.asarray(X.sum(axis=1)).ravel(); ng=np.diff(X.indptr)
    keep=(total>=500)&(ng>=300)&(ng<8000)
    rows.append(dict(sample=re.search(r'_([A-Z]+[0-9]+)_',p.name).group(1),total_barcodes=len(total),kept=int(keep.sum()),
                     median_counts=float(np.median(total[keep])),median_genes=float(np.median(ng[keep]))))
    kept.append((p,genes,barcodes,X[keep],total[keep],ng[keep]))
print(pd.DataFrame(rows).to_string(index=False))
# combine
all_genes=kept[0][1]
assert all(np.array_equal(all_genes,g[1]) for g in kept)
X=sparse.vstack([x[3] for x in kept],format='csr')
obs=[]
for p,genes,bc,xx,total,ng in kept:
    sample=re.search(r'_([A-Z]+[0-9]+)_',p.name).group(1)
    for b,t,n in zip(bc,total,ng): obs.append((sample,b,int(t),int(n)))
obs=pd.DataFrame(obs,columns=['sample','barcode','counts','n_genes'])
obs['donor']=obs['sample'].str.extract(r'([0-9]+)').astype(int)
obs['region']=np.where(obs['sample'].str.startswith('SFG'),'SFG','EC')
braak={1:0,2:0,3:0,4:2,5:2,6:2,7:2,8:6,9:6,10:6}
obs['braak']=obs['donor'].map(braak)
obs['stage']=obs['braak'].map({0:'control',2:'Braak2',6:'Braak6'})
obs.index=[f'{s}_{b}' for s,b in zip(obs['sample'],obs['barcode'])]
print('combined',X.shape,'counts',int(X.sum()))
# Save compact inputs for clustering/normalization.
sparse.save_npz(OUT/'tau_counts_cells_x_genes.npz',X)
pd.DataFrame({'gene':all_genes}).to_csv(OUT/'tau_genes.csv',index=False)
obs.to_csv(OUT/'tau_obs.csv')
