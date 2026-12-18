import os,gzip
from scipy import io
import pandas as pd,numpy as np
from statsmodels.stats.proportion import proportion_confint
root='/app/data/geo/GSE256435_direct/'
expected={'barcodes.tsv.gz':None,'genes.tsv.gz':None,'matrix.mtx.gz':90373006}
for f,known in expected.items():
 with gzip.open(root+f,'rb') as stream:
  while stream.read(1024*1024):pass
 print('GZIP VALID',f,os.path.getsize(root+f),flush=True)
assert os.path.getsize(root+'matrix.mtx.gz')==expected['matrix.mtx.gz']
gene_rows=pd.read_csv(root+'genes.tsv.gz',sep='\t',header=None,names=['ENSG','symbol']); genes=list(gene_rows.symbol.astype(str).str.upper())
barcodes=pd.read_csv(root+'barcodes.tsv.gz',sep='\t',header=None)[0].tolist()
M=io.mmread(root+'matrix.mtx.gz').tocsc();assert M.shape==(len(genes),len(barcodes)); print('matrix',M.shape,'barcodes',len(barcodes),flush=True)
features=['HRH1','TRPV1','SCN9A','SCN10A','SCN11A','NTRK1','NTRK3','NEFM','UCHL1','PRPH','TUBB3','SNAP25','POU4F1','ISL1','TUBB2A','EPCAM','PECAM1','KDR','PTPRC','COL1A1']
counts={}
for f in features:
 if f in genes:counts[f]=M[genes.index(f),:].toarray().ravel()
counts=pd.DataFrame(counts);hrh1=counts.HRH1>0;trpv1=counts.TRPV1>0; neuronal=(counts[['TUBB3','UCHL1','PRPH']].max(axis=1)>0)
print('total_cells',len(barcodes),'HRH1+',int(hrh1.sum()),'TRPV1+',int(trpv1.sum()),'coexpressing',int((hrh1&trpv1).sum()),'any pan neuronal marker TUBB3 UCHL1 PRPH',int(neuronal.sum()),flush=True)
for key,d in pd.DataFrame({'HRH1':hrh1,'TRPV1':trpv1,'both':hrh1&trpv1,'HRH1_without_TRPV1':hrh1&~trpv1}).items():
 if key in ['HRH1','TRPV1']:
  low,high=proportion_confint(int(d.sum()),len(d),method='wilson')
  print(key,'n',int(d.sum()),'fraction',d.mean(),'95pct_CI',low,high,flush=True)
print('HRH1+ | TRPV1+ conditional fraction',float(hrh1[trpv1].mean()),'95 CI',proportion_confint(int((hrh1&trpv1).sum()),int(trpv1.sum()),method='wilson'),flush=True)
print('marker detection')
for c in counts.columns:
 print(c,int((counts[c]>0).sum()),'/',len(counts),'mean UMI',float(counts[c].mean()),flush=True)
summary=pd.DataFrame([{'cells':len(barcodes),'HRH1_positive':(hrh1).sum(),'TRPV1_positive':trpv1.sum(),'HRH1_and_TRPV1':(hrh1&trpv1).sum(),'HRH1_without_TRPV1':(hrh1&~trpv1).sum(),'pan_neuronal_marker_positive':neuronal.sum(),'HRH1_and_pan_neuronal_marker':(hrh1&neuronal).sum()}]); summary.to_csv('/app/analysis/outputs/sensory_sc_summary.csv',index=False)
counts.to_csv('/app/analysis/outputs/sensory_sc_marker_counts.csv.gz',index=False)
