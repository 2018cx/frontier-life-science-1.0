import gzip,numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
p='/app/analysis/data/GSE162120_counts.txt.gz'
with gzip.open(p,'rt') as f:
 header=f.readline().rstrip('\n').split(); rows=[l.rstrip('\n').split() for l in f]
# extract all ENSG rows to array; find NOS2 ENSG00000007171
ids=[r[0].split('.')[0] for r in rows]; arr=np.array([[float(x) if x not in ('','NA') else np.nan for x in r[1:]] for r in rows]);print('shape',arr.shape,'NOS2',('ENSG00000007171' in ids))
# parse meta
with gzip.open('/app/analysis/data/GSE162120_meta.gz','rt',errors='replace') as f:lines=f.readlines()
titles=next([x.strip('"') for x in l.rstrip('\n').split('\t')[1:]] for l in lines if l.startswith('!Sample_title'))
subj=treat=timepoint=smoke=None
for l in lines:
 if l.startswith('!Sample_characteristics_ch1'):
  vals=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
  if vals[0].startswith('subject:'):subj=vals
  elif vals[0].startswith('treatment:'):treat=vals
  elif vals[0].startswith('timepoint:'):timepoint=vals
  elif vals[0].startswith('smoking_status:'):smoke=vals
# exact column order from counts header matches titles
assert header==titles,len((len(header),len(titles)))
treat=np.array([x.replace('treatment: ','') for x in treat]);timepoint=np.array([x.replace('timepoint: ','') for x in timepoint]);subj=np.array([x.replace('subject: ','') for x in subj]);smoke=np.array([x.replace('smoking_status: ','') for x in smoke])
print(pd.crosstab(treat,timepoint));print('subjects repeated',pd.Series(subj).value_counts().value_counts())
# library normalize logCPM
lib=arr.sum(0); cpm=np.log2(arr/lib*1e6+1)
# NOS2 expression
x=cpm[ids.index('ENSG00000007171')]
for tr in ['FOR','SAL/FLU','FOR/BUD']:
 for tp in ['pre-treatment','post-treatment']:
  m=(treat==tr)&(timepoint==tp);print(tr,tp,'n',m.sum(),'mean logCPM',x[m].mean(),'sd',x[m].std(ddof=1))
# paired changes by treatment for subjects with pre/post
for tr in ['FOR','SAL/FLU','FOR/BUD']:
 ps=[];qs=[];ds=[];cns=[]
 for s in sorted(set(subj)):
  mp=(subj==s)&(treat==tr)&(timepoint=='pre-treatment');mq=(subj==s)&(treat==tr)&(timepoint=='post-treatment')
  if mp.sum()==1 and mq.sum()==1:
   ps.append(x[mp][0]);qs.append(x[mq][0]);
 print('\n',tr,'paired n',len(ps),'delta mean post-pre',np.mean(np.array(qs)-np.array(ps)),'sd',np.std(np.array(qs)-np.array(ps),ddof=1),'paired t p',stats.ttest_rel(qs,ps))
# Interaction post-pre difference ICS vs control FOR: paired difference regression with post*group
rowsdf=[]
for s in sorted(set(subj)):
 for tr in ['FOR','SAL/FLU','FOR/BUD']:
  mp=(subj==s)&(treat==tr)&(timepoint=='pre-treatment');mq=(subj==s)&(treat==tr)&(timepoint=='post-treatment')
  if mp.sum()==1 and mq.sum()==1:rowsdf.append({'subject':s,'trt':tr,'delta':x[mq][0]-x[mp][0],'pre':x[mp][0],'smoke':smoke[mp][0]})
df=pd.DataFrame(rowsdf);print('paired deltas',df.groupby('trt').delta.agg(['count','mean','std']))
# contrast ICS vs FOR only; include pre level and smoking
sub=df[df.trt.isin(['FOR','FOR/BUD','SAL/FLU'])].copy();sub['ics']=sub.trt.isin(['SAL/FLU','FOR/BUD']).astype(int)
mod=smf.ols('delta ~ ics + pre + C(smoke)',data=sub).fit();print('ADJ all ICS vs FOR beta',mod.params['ics'],'CI',mod.conf_int().loc['ics'].to_dict(),'p',mod.pvalues['ics'])
for tr in ['SAL/FLU','FOR/BUD']:
 sub=df[df.trt.isin(['FOR',tr])].copy();sub['ics']=(sub.trt==tr).astype(int);mod=smf.ols('delta ~ ics + pre + C(smoke)',data=sub).fit();print('ADJ',tr,'vs FOR beta',mod.params['ics'],'CI',mod.conf_int().loc['ics'].to_dict(),'p',mod.pvalues['ics'])
# global BH paired deltas ICS vs FOR raw logCPM? Only paired samples, compare post-pre linear model per gene too huge; use paired t on raw delta of logCPM per group
