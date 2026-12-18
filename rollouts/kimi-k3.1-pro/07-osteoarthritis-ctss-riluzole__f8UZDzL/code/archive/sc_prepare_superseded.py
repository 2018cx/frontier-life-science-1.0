from pathlib import Path
from scipy import sparse
from scipy.io import mmread
import gzip
import numpy as np,pandas as pd
from singlecell_final import NAMES,ROOT,OUT,GENES
meta=pd.read_csv('/app/data/geo/GSE255460_metadata.csv.gz')
obs_blocks=[];counts_blocks=[];qc=[]
for name in NAMES:
 prefix=ROOT/name
 obs=meta[meta.new_ID==name].copy()
 assert len(obs)==len(meta[meta.ID==name])
 with gzip.open(prefix/f'{name}_barcodes.tsv.gz','rt') as f:barcodes=[line.strip() for line in f if line.strip()]
 features=pd.read_csv(prefix/f'{name}_features.tsv.gz',sep='\t',header=None,names=['ENSG','gene','kind'])
 cellbarcode=obs.X.str.split('.',n=1).str[-1].str.rsplit('-',n=1).str[0]
 clean=pd.Series(barcodes).str.replace(r'-1$','',regex=True)
 order=pd.Index(clean).get_indexer(cellbarcode)
 path=prefix/f'{name}_matrix_verified.mtx.gz'
 assert path.exists() and Path(str(path)+'.valid').exists(),name
 matrix=mmread(path).tocsc()[:,order].tocsr()
 total=np.asarray(matrix.sum(axis=0)).ravel();detected=np.asarray((matrix>0).sum(axis=0)).ravel()
 drop=(total-obs.nCount_RNA.to_numpy())/total
 assert np.all((drop>=-1e-8)&(drop<.15))
 assert len(obs)==order.size and matrix.shape== (features.shape[0],len(obs)) and (order>=0).all()
 qc.append(dict(ID=name,raw_columns=len(barcodes),annotated_cells=len(obs),median_relative_UMI_drop=np.median(drop),max_relative_UMI_drop=drop.max(),median_detected_gene_increase=np.median(detected-obs.nFeature_RNA)))
 obs.nCount_RNA=total;obs.nFeature_RNA=detected;obs['new_ID']=name
 idx=np.array([features.index[features.gene==gene][0] for gene in GENES])
 df=pd.DataFrame(matrix[idx,:].T.toarray(),columns=GENES,index=obs.X)
 df['nCount_RNA']=total
 df.to_pickle(OUT/f'{name}_selected_raw.pkl')
 print(name,len(obs),matrix.shape,'CTSS nonzero',int((df.CTSS>0).sum()),'UMI drop',np.median(drop),flush=True)
 obs_blocks.append(obs[['X','new_ID','sample','trait','group','celltype']]);counts_blocks.append(df)
obs=pd.concat(obs_blocks).set_index('X')
ctss=pd.concat(counts_blocks)
assert len(obs)==len(ctss)==135896 and np.array_equal(obs.index,ctss.index)
obs=obs.join(ctss.drop(columns=['nCount_RNA']))
for gene in GENES:obs['cp10k_'+gene]=obs[gene]/obs.nCount_RNA*1e4
obs.to_pickle(OUT/'GSE255460_final_selected_cells.pkl')
pd.DataFrame(qc).to_csv(OUT/'singlecell_QC_report.csv',index=False)
print('COMPLETE',obs.shape,obs['sample'].nunique(),flush=True)
