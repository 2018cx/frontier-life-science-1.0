import pandas as pd,numpy as np
from itertools import product
from scipy.stats import spearmanr,ttest_1samp,ranksums
m=pd.read_csv('analysis/data/UCSC_GSE135893_meta.tsv',sep='\t')
genes=['TNIK','CTHRC1','COL1A1','COL3A1','POSTN','ACTA2']
for g in genes:
 m[g]=np.load('analysis/data/GSE135893_'+g+'_raw_counts.npy')
# Global exclusion of HAS1 single-donor cluster; each donor's activated versus ordinary fibroblast-like states are matched internally.
states={'myofibroblast':['Myofibroblasts'],'referencefibroblast':['Fibroblasts','PLIN2+ Fibroblasts']}
cols=[]
for (donor,diag),g in m[m.Diagnosis=='IPF'].groupby(['Sample_Name','Diagnosis']):
 rec={'donor':donor,'Diagnosis':diag}
 for k,types in states.items():
  d=g[g.celltype.isin(types)]
  if not len(d):continue
  for gene in genes:
   rec[k+'_cells']=len(d);rec[gene+'_'+k+'_det']=np.mean(d[gene]>0)
   rec[gene+'_'+k+'_normmean']=np.mean(d[gene]/d.nCount_RNA)
  rec[k+'_mean_lib']=d.nCount_RNA.mean();rec[k+'_mean_genes']=d.nFeature_RNA.mean();rec[k+'_median_lib']=d.nCount_RNA.median()
 if any(k=='myofibroblast_cells' and rec[k]>=20 and rec.get('referencefibroblast_cells',0)>=20 for k in rec):cols.append(rec)
w=pd.DataFrame(cols).set_index('donor')
print('paired cell state donors',len(w));print(w[['myofibroblast_cells','referencefibroblast_cells','TNIK_myofibroblast_det','TNIK_referencefibroblast_det','myofibroblast_mean_lib','referencefibroblast_mean_lib']].to_string())
rng=np.random.default_rng(182)
for gene in ['TNIK']+genes[1:]:
 d=w[gene+'_myofibroblast_normmean']-w[gene+'_referencefibroblast_normmean']
 valid=d.notna();a=d[valid].to_numpy()
 signs=np.array(list(product([-1,1],repeat=len(a))))
 perms=signs@a
 # detection exact matched test separately
 det=(w.loc[valid,gene+'_myofibroblast_det']-w.loc[valid,gene+'_referencefibroblast_det']).to_numpy()
 obs=det.mean();pp=np.mean(abs(signs@det)>abs(det.sum())-1e-12)
 print('STATE',gene,'n',len(d[valid]),'exactpaired_delta_detection',obs,'flip_p',pp,'mean_scaled_delta',a.mean(),'ttest',ttest_1samp(a,0).pvalue,'positive',np.mean(d>0))
for col in ['mean_lib','mean_genes']:
 d=w['myofibroblast_'+col]-w['referencefibroblast_'+col]
 a=d.dropna().to_numpy();signs=np.array(list(product([-1,1],repeat=len(a))))
 print('Paired depth',col,'delta',np.mean(a),'exact_p',np.mean(abs(signs@a)>=abs(a.sum())-1e-12))
# Detection given library depth: fit downsample each myofibroblast/recipient to 1000 nCount_RNA quantile random cell threshold no pseudo tester.
w['myofibroblast_lib_ratio']=w.myofibroblast_mean_lib/w.referencefibroblast_mean_lib
print('TNIKdelta_capturecorr',spearmanr(w.myofibroblast_lib_ratio,w.TNIK_myofibroblast_det-w.TNIK_referencefibroblast_det))
w.to_csv('analysis/results/IPF_paired_cell_state.csv')
