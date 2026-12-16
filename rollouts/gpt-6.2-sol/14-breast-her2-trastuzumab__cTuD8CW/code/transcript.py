import csv, gzip, re
from pathlib import Path
import pandas as pd,numpy as np
from scipy import stats
import statsmodels.formula.api as smf
from human import soft
A=Path(__file__).parent

def readmatrix(file, probes):
 found={}
 with gzip.open(A/file,'rt') as f:
  for row in csv.reader(f,delimiter='\t'):
   if not row:continue
   if row[0]=='ID_REF': ids=row[1:]
   if row[0] in probes: found[row[0]]=row[1:]
 return pd.DataFrame(found,index=ids).apply(pd.to_numeric,errors='coerce')

def trial():
 probe='216836_s_at'; a=readmatrix('GSE50948.txt.gz',[probe]); y=soft('GSE50948_samples.soft').set_index('GSM').join(a.rename(columns={probe:'RNA'})); y['HER2_Ct']=pd.to_numeric(y['her2.ct'],errors='coerce');y['BGUS_Ct']=pd.to_numeric(y['bgus.ct'],errors='coerce');y['qPCR']=y.BGUS_Ct-y.HER2_Ct
 assert not y.RNA.isna().any(); print('Pretreatment assay distribution',y.groupby('her2')[['RNA','qPCR']].agg(['count','median']).to_string()); z=y[['RNA','qPCR']].dropna();print('qPCR and RNA',len(z),stats.spearmanr(z.RNA,z.qPCR));y=y[y.her2=='HER2+'].copy();y['Tx']=y.arm.eq('HER2+ CT H').astype(int);y['pCR']=y.pcr.eq('pCR').astype(int);y['RNAcenter']=y.RNA-y.RNA.mean();y['ER']=y.er.eq('ER+').astype(int)
 mod=smf.logit('pCR ~ Tx * RNAcenter + ER',data=y).fit(disp=False); print('Exploratory logistic interaction');print(mod.summary2().tables[1].to_string());
 for k,d in y.groupby('Tx'): print('RNA medians RD/pCR, Tx',k,d.groupby('pCR').RNA.median().to_dict())

def window():
 pl=A/'GPL14951_probes.tsv'; a=[]
 with pl.open() as f:
  for l in f:
   al=l.rstrip('\n').split('\t');
   if len(al)>11 and al[11] in ['ERBB2','ERBB3','MKI67']:a.append((al[0],al[11]))
 print('window annotation',a); mat=readmatrix('window.gz',set(x[0] for x in a)); y=soft('GSE114082.extra').set_index('GSM').join(mat); print('matrix/soft',mat.shape,len(y),mat.index.isin(y.index).sum());
 for pid,g in a:
  if pid not in y:continue
  w=y.pivot(index='patient id',columns='time',values=pid).dropna();d=w.Post-w.Pre; print(pid,g,len(d),'pre/post/change median',w.Pre.median(),w.Post.median(),d.median(),'decrease',sum(d<0),'Wilcoxon p',stats.wilcoxon(d).pvalue)
if __name__=='__main__':trial();window()
