from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import issparse
from scipy import stats

root=Path(__file__).resolve().parent.parent
path=root/'data/geo/GSE302888'
features=pd.read_csv(path/'features.tsv.gz',sep='\t',header=None)
barcodes=pd.read_csv(path/'barcodes.tsv.gz',sep='\t',header=None)
print('features columns',features.shape,'barcodes',len(barcodes),'feature first',features.iloc[0].tolist())
matrix=mmread(gzip.open(path/'matrix.mtx.gz')).tocsr()
print('matrix shape',matrix.shape,'nonzeros',matrix.nnz,'sum counts',matrix.sum())
if matrix.shape[0]!=len(features):matrix=matrix.T.tocsr()
genes=features[1].astype(str) if matrix.shape[0]==len(features) else features[0].astype(str)
index={g:i for i,g in enumerate(genes)}
query=['ATP4A','ATP4B','KCNE2','ATP12A','ATP1A1','HRH2','CCKBR','CHRM3','CHRM1','HRH1','HDC','CHGA','CHGB','CLDN18','PGA5','PGC','MUC5AC','MUC6','GAST','LIPF','EPCAM','PTPRC','COL1A1','LUM','NEAT1']
subs=pd.DataFrame(matrix[[index[g] for g in query if g in index]].T.todense(),columns=[g for g in query if g in index])
subset_names=['ATP4A','ATP4B','KCNE2','HRH2','CCKBR','CHRM3','HRH1','EPCAM','PTPRC','COL1A1','LUM']
subset=pd.DataFrame(matrix[[index[g] for g in subset_names]].T.todense(),columns=subset_names)
n_umi=np.asarray(matrix.sum(axis=0)).ravel()
ngene=np.asarray((matrix>0).sum(axis=0)).ravel()
anchors=(subset[['ATP4A','ATP4B']].sum(axis=1)>0)
strong_anchor=(subset[['ATP4A','ATP4B']].sum(axis=1)>=5)
epithelial=(subset.EPCAM>0)
print('total UMI',n_umi.sum(),'median UMI/cell',np.median(n_umi),'median features/cell',np.median(ngene))
print('anchor cells any',anchors.sum(),'>=5 pump UMI',strong_anchor.sum(),'EPCAM+',epithelial.sum())
print('chair median UMI',np.median(n_umi[anchors]),'other epithelial',np.median(n_umi[epithelial & ~anchors]))
rows=[]
for g in subset_names:
 v=subset[g].to_numpy()
 group_masks=[('ATP4A_or_ATP4B_positive',np.asarray(anchors)),('ATP4A_or_ATP4B_negative',~np.asarray(anchors)),('ATP4A_or_ATP4B_negative_EPCAM_positive',~np.asarray(anchors)&np.asarray(epithelial)),('strong_ATP4_parietal',np.asarray(strong_anchor))]
 for group,mask in group_masks:
  positive=v[mask]>0
  rows.append({'gene':g,'group':group,'cells':mask.sum(),'positive':positive.sum(),'fraction':positive.mean(),'mean_UMI':v[mask].mean(),'median_in_positive':np.median(v[mask][positive]) if positive.any() else np.nan})
if (strong_anchor & epithelial).sum():
 a=strong_anchor; b=epithelial & ~strong_anchor
 print('strong pump vs other EPCAM coexpression odds ratios (Haldane 0.5)')
 for g in ['HRH2','CCKBR','CHRM3','KCNE2','ATP4A','ATP4B','ATP4A']:
  aa=subset.loc[a,g]>0;bb=subset.loc[b,g]>0
  print(g,'pump',aa.sum(),len(aa),'other',bb.sum(),len(bb),'OR',stats.fisher_exact([[aa.sum(),len(aa)-aa.sum()],[bb.sum(),len(bb)-bb.sum()]]))
co=pd.DataFrame(rows)
co.to_csv(root/'analysis/tables/GSE302888_coexpression.tsv',sep='\t',index=False)
print(co[co.group.isin(['ATP4A_or_ATP4B_positive','ATP4A_or_ATP4B_negative_EPCAM_positive','strong_ATP4_parietal'])].to_string(index=False))
subset['barcode']=barcodes.iloc[:,0].values
subset.to_csv(root/'analysis/tables/GSE302888_marker_matrix.tsv',sep='\t',index=False)
