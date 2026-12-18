"""Cell-level UMI detection in human coronary scRNA-seq, not bulk expression."""
import gzip,numpy as np,pandas as pd
filename='analysis/data/GSE131778_scRNAseq.txt.gz'
data={}
with gzip.open(filename,'rt') as f:
 cells=f.readline().rstrip().split('\t')
 print('cells',len(cells))
 wanted=['CACNA1C','CACNA1D','CACNA1S','ACTA2','TAGLN','MYH11','CNN1','LUM','DCN','PECAM1','PTPRC','RYR2']
 for line in f:
  a=line.rstrip().split('\t');g=a[0]
  if g in wanted:
   data[g]=np.array(list(map(float,a[1:])))
   print(g,len(data[g]),'nonzero',(data[g]>0).sum(),'total',data[g].sum(),'max',data[g].max())
total=sum(data[x] for x in ['ACTA2','TAGLN','MYH11','CNN1'])
print('CACNA1C positive cells with SMC marker',[(g,(data['CACNA1C'][data[g]>0]>0).sum()) for g in ['ACTA2','TAGLN','MYH11','CNN1']])
for threshold in range(1,21):
 s=total>=threshold
 print('SMC_sum >=',threshold,'cells',s.sum(),'CACNA1C_detected',((data['CACNA1C']>0)&s).sum(),'rate',(data['CACNA1C'][s]>0).mean())
pd.DataFrame({**data,'SMC_sum':total}).to_csv('analysis/outputs/GSE131778_selected_genes.tsv',sep='\t',index=False)
