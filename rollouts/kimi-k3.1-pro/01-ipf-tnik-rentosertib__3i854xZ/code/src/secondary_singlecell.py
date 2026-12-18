import pandas as pd,numpy as np,json,zlib
from scipy.stats import spearmanr,mannwhitneyu,ttest_ind
from itertools import combinations
m=pd.read_csv('analysis/data/UCSC_GSE135893_meta.tsv',sep='\t')
genes=['TNIK','CTHRC1','COL1A1','COL3A1','POSTN','ACTA2','MKI67','MAP4K4','TAOK1','TAOK2','TAOK3']
counts={g:np.load('analysis/data/GSE135893_'+g+'_raw_counts.npy') for g in genes}
mask=(m.celltype.isin(['Myofibroblasts','HAS1 High Fibroblasts','PLIN2+ Fibroblasts','Fibroblasts'])).to_numpy()&(m.Diagnosis.to_numpy()=='IPF')&(m.Sample_Name.to_numpy()!='TILD001')
md=m[mask].copy()
x=pd.DataFrame({g:counts[g][mask] for g in genes},index=md.Cell)
# Standard pseudobulk per donor: activated score measured at gene level normalized by total transcript depth.
md['fibrosis_score']=np.mean([x[g].to_numpy()/md.nCount_RNA.to_numpy() for g in ['CTHRC1','COL1A1','COL3A1','POSTN']],axis=0)
print('IPF8donors TNIK detection and fibrosis expression Spearman')
rows=[]
for donor,gb in md.groupby('Sample_Name'):
 i=gb.index.to_numpy(); scores=x.loc[gb.Cell];t=scores.TNIK.to_numpy()/gb.nCount_RNA.to_numpy()
 for gene in ['CTHRC1','COL1A1','COL3A1','POSTN','MKI67']:
  n=len(i)
  rho,p=spearmanr(t, scores[gene].to_numpy()/gb.nCount_RNA.to_numpy())
  # Within-cell compositional measures exhibit zero inflation sharing normalization, donot equate as causal.
  rows.append((donor,gene,rho,p,n))
print(pd.DataFrame(rows,columns=['donor','gene','rho','p','n']).to_string(index=False))
# Treatments independently TGFb standard mean log2cpm implementing nonparametric n3 replication.
p=pd.read_csv('analysis/results/GSE272972_log2CP1M.csv')
print(p.columns)
print('TGFb exact p two-sided for all zero/one/14 possible reassignments')
a=p[(p.editing=='CTRL')&(~p.treated)].TNIK.to_numpy();b=p[(p.editing=='CTRL')&p.treated].TNIK.to_numpy()
ob=b.mean()-a.mean();pool=np.r_[a,b];tests=np.array([pool[z].mean()-pool[list(ii)].mean() for ii in combinations(range(6),3) for z in [np.array([i not in ii for i in range(6)])]])
print('obs',ob,'permutation',np.mean(np.abs(tests)>=abs(ob)-1e-12))
