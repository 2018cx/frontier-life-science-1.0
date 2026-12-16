from pathlib import Path
import json, re
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.proportion import confint_proportions_2indep
A=Path(__file__).parent

def soft(name):
 out=[]
 for line in (A/name).read_text().splitlines():
  if line.startswith('^SAMPLE = '): out.append({'GSM':line.split(' = ')[1]})
  if line.startswith('!Sample_characteristics_ch1 = '):
   k,_,v=line.split(' = ',1)[1].partition(': ');out[-1][k]=v
 return pd.DataFrame(out)

def tcga():
 def load(key): return pd.DataFrame(json.loads((A/f'tcga_{key}.json').read_text()))
 x=load('samples').query('sampleType == "Primary Solid Tumor"').set_index('sampleId')[['patientId']];print('Primary samples, patients',len(x),x.patientId.nunique()); assert not x.patientId.duplicated().any()
 for key,col in [('gistic','CNA'),('rna_seq_v2_mrna','RNA'),('rppa','RPPA')]:
  d=load(key); assert not d.sampleId.duplicated().any(); x=x.join(d.set_index('sampleId').value.rename(col))
 print('Primary completeness',x.count().to_dict()); print('CNA counts',x.CNA.value_counts().sort_index().to_dict()); print('amplified fraction',x.CNA.dropna().eq(2).mean())
 for col in ('RNA','RPPA'):
  y=x.dropna(subset=['CNA',col]); print(col,'paired',len(y)); print(y.groupby('CNA')[col].agg(n='size',median='median',q25=lambda z:z.quantile(.25),q75=lambda z:z.quantile(.75)).to_string()); print('rank correlation',stats.spearmanr(y.CNA,y[col])); hi=y[y.CNA==2][col]; lo=y[y.CNA==0][col]; print('amp vs neutral',stats.mannwhitneyu(hi,lo,alternative='two-sided'),'AUC',stats.mannwhitneyu(hi,lo).statistic/(len(hi)*len(lo)), 'median ratio',hi.median()/lo.median() if col=='RNA' else 'not applicable'); print('amp <= neutral p95; neutral p95',sum(hi<=lo.quantile(.95)),len(hi),lo.quantile(.95))
 y=x.dropna(subset=['RNA','RPPA']); print('RNA / RPPA',len(y),stats.spearmanr(y.RNA,y.RPPA));x.to_csv(A/'tables/tcga_matched.csv')

def trial():
 y=soft('GSE50948_samples.soft'); y['pCR']=y.pcr.map({'pCR':1,'RD':0}); print('trial GSM/patient uniqueness',len(y),y.GSM.nunique(),y[['centerid','patid']].drop_duplicates().shape[0]); print(pd.crosstab([y.her2,y.arm],y.pcr)); print(pd.crosstab(y.arm,y.er));
 def compare(y):
  t=y[y.arm=='HER2+ CT H'].pCR.dropna(); c=y[y.arm=='HER2+ CT'].pCR.dropna(); a,b,n,m=int(t.sum()),int(c.sum()),len(t),len(c)
  if not(n and m):return
  print('pCR with/without',a,n,b,m,'risks',a/n,b/m,'risk diff',a/n-b/m,'Newcombe CI',confint_proportions_2indep(a,n,b,m,compare='diff',method='newcomb'),'Fisher',stats.fisher_exact([[a,n-a],[b,m-b]]));
 compare(y)
 for label,d in y.groupby('er'): print(label); compare(d)
 y[['GSM','centerid','patid','her2','arm','er','pr','pcr']].to_csv(A/'tables/GSE50948_outcomes.csv',index=False)

def window():
 y=soft('GSE114082.extra'); print('window',y.shape,y.time.value_counts().to_dict(),y['patient id'].nunique());
 for met in ['clinical dimension','ki67 %']:
  y[met]=pd.to_numeric(y[met],errors='coerce'); p=y.pivot(index='patient id',columns='time',values=met).dropna();d=p.Post-p.Pre
  print(met,len(d),'medians before after diff',p.Pre.median(),p.Post.median(),d.median(),'decrease/tie/increase',sum(d<0),sum(d==0),sum(d>0),'Wilcoxon',stats.wilcoxon(d))
 y[['GSM','patient id','time','clinical dimension','ki67 %']].to_csv(A/'tables/GSE114082_window.csv',index=False)
if __name__=='__main__':tcga();trial();window()
