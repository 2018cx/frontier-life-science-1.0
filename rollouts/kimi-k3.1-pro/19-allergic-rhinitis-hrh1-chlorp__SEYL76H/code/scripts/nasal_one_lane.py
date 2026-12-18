import gzip,os
from scipy import io
import numpy as np,pandas as pd
from statsmodels.stats.proportion import proportion_confint
root='/app/data/geo/GSE261706_direct/'
expected=41509340
for f in ['AR1.mtx.gz','barcodes.tsv.gz','features.tsv.gz']:
 with gzip.open(root+f,'rb') as stream:
  while stream.read(1024*1024):pass
 print('GZIP_OK',f,os.path.getsize(root+f),flush=True)
assert os.path.getsize(root+'AR1.mtx.gz')==expected
bc=pd.read_csv(root+'barcodes.tsv.gz',header=None)[0].tolist();ft=pd.read_csv(root+'features.tsv.gz',sep='\t',header=None);genes=ft.iloc[:,1].str.upper().tolist()
M=io.mmread(root+'AR1.mtx.gz').tocsc();assert M.shape==(len(genes),len(bc));print('shape',M.shape,'cells',len(bc),flush=True)
markers=['HRH1','EPCAM','KRT18','KRT8','PECAM1','VWF','KDR','EMCN','PTPRC','COL1A1','DCN','LUM','ACTA2','TUBB3','UCHL1','PRPH','SCN9A','SCN10A','TRPV1','NTRK1','NTRK3','SNAP25','NEFM','PLP1','MPZ','S100B']
d={k:(M[genes.index(k),:].toarray().ravel() if k in genes else np.zeros(len(bc))) for k in markers};d=pd.DataFrame(d)
for k in markers:
 n=int((d[k]>0).sum());print(k,n,'fraction',n/len(bc),'total UMIs',int(d[k].sum()),flush=True)
for k,mask in [('VE endothelium >=2 positive endothelial markers',(d[['PECAM1','VWF','KDR','EMCN']]>0).sum(axis=1)>=2),('epithelial >=2 EPCAM genes',(d[['EPCAM','KRT18','KRT8']]>0).sum(axis=1)>=2),('pan-neuronal TUBB3 or UCHL1',d[['TUBB3','UCHL1']].gt(0).any(axis=1)),('fibroblast >=2 COL1A1 DCN LUM',(d[['COL1A1','DCN','LUM']]>0).sum(axis=1)>=2),('lympho/myeloid PTPRC+',d.PTPRC>0)]:
 n=int(mask.sum());hp=int((d.HRH1[mask]>0).sum())
 print(k,'cells',n,'HRH1+',hp,'fraction',hp/n if n else None,flush=True)
 if n and (d.HRH1[mask]>0).sum():
  other=d.loc[mask & d.HRH1.gt(0),markers].gt(0).sum();print('HRH1+ in class markers',other.to_dict(),flush=True)
h=d.HRH1>0
print('HRH1 positive cells with PECAM1',int((h&d.PECAM1.gt(0)).sum()),'KDR',int((h&d.KDR.gt(0)).sum()),'VWF',int((h&d.VWF.gt(0)).sum()),'TUBB3',int((h&d.TUBB3.gt(0)).sum()),'UCHL1',int((h&d.UCHL1.gt(0)).sum()),'SCN9A',int((h&d.SCN9A.gt(0)).sum()),'TRPV1',int((h&d.TRPV1.gt(0)).sum()),'EPCAM',int((h&d.EPCAM.gt(0)).sum()),'PTPRC',int((h&d.PTPRC.gt(0)).sum()))
d.to_csv('/app/analysis/outputs/nasal_AR1_marker_counts.csv.gz',index=False)
summary={'sample':'GSM8149310 AR1lane1','barcodes':len(bc),'HRH1_positive':int(h.sum()),'HRH1_UMI':int(d.HRH1.sum()),'pan_neuronal_TUBB3_or_UCHL1_positive':int(d[['TUBB3','UCHL1']].gt(0).any(axis=1).sum()),'PECAM1_positive':int(d.PECAM1.gt(0).sum()),'HRH1_and_PECAM1':int((h&d.PECAM1.gt(0)).sum()),'HRH1_and_TUBB3_or_UCHL1':int((h&d[['TUBB3','UCHL1']].gt(0).any(axis=1)).sum()),'endothelial_two_markers':int(((d[['PECAM1','VWF','KDR','EMCN']]>0).sum(axis=1)>=2).sum())}
pd.DataFrame([summary]).to_csv('/app/analysis/outputs/nasal_AR1_summary.csv',index=False)
