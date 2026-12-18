import pandas as pd,numpy as np
from scipy.stats import binom,norm
from itertools import product
m=pd.read_csv('analysis/data/UCSC_GSE135893_meta.tsv',sep='\t')
m['TNIK']=np.load('analysis/data/GSE135893_TNIK_raw_counts.npy')
# Null no cell-state effect after conditioning on total transcript depth. Ignore gene counts >1; expected presence=1-prod_{i=0}^{C-1} (1-nGene/(N-i)).
# Sampling within each cell conditional on observed UMI nGene: Gene dropout 1 - (1-nGene)^1 approximation for presence expectation; exact integer hypergeometric.
N=m.nCount_RNA.to_numpy().astype(int);g=m.nFeature_RNA.to_numpy().astype(int)
k=np.minimum(g,20);expr=np.log(1-np.minimum(k/N,.999999));P=1-np.exp(expr)
pair=pd.read_csv('analysis/results/IPF_paired_cell_state.csv')
for name,ct in [('myofibroblast',['Myofibroblasts']),('other',['Fibroblasts','PLIN2+ Fibroblasts'])]:
 G=m[m.Diagnosis.eq('IPF') & m.celltype.isin(ct)].groupby('Sample_Name').agg(n=('TNIK','size'),positive=('TNIK',lambda x:(x>0).sum()))
 G['N']=m.loc[m.Diagnosis.eq('IPF') & m.celltype.isin(ct)].groupby('Sample_Name').nCount_RNA.mean()
 p2=[]
 for donor,g in m[m.Diagnosis.eq('IPF') & m.celltype.isin(ct)].groupby('Sample_Name'):
  ii=m.index.get_indexer(g.index)
  p2.append(P[ii].mean())
 G['expected_presence']=p2
 print(name, G.to_string())
# Downsampling resampling capturing sensitivity: sample every cell to gene-level expectation, paired compare target detection to other; one t-test significance potential no concern for depth-only false positive.
obs=[];D=[]
for donor,g in m[m.Diagnosis.eq('IPF')&m.celltype.isin(['Myofibroblasts','Fibroblasts','PLIN2+ Fibroblasts'])].groupby('Sample_Name'):
 a=g[g.celltype=='Myofibroblasts'];b=g[g.celltype!='Myofibroblasts']
 if len(a)<20 or len(b)<20:continue
 q=m.loc[a.index];ii=m.index.get_indexer(q.index); n=m.loc[b.index]
 aa=q.TNIK.sum() - np.sum(P[ii]);ii2=m.index.get_indexer(n.index)
 bb=n.TNIK.sum()-np.sum(P[ii2])
 # correct expected number on observed TNIK conditional library depth only, no predicted state model
 # Compare Appendix ECDF relative proportions: standardized residual per state.
 print('donor',donor,'observed counts myofib-other',len(a),len(b),'conditional expected probs per gene features',P[ii].mean(),P[ii2].mean(),'actual',np.mean(aa>0),np.mean(bb>0))
 choose=binom.rvs(n=q.nFeature_RNA.astype(int),p=1/P[ii],size=100) if False else None
# No hard proof from library size alone: depth saturation estimate using gene count not robust to capture identity; use only as sensitivity.
