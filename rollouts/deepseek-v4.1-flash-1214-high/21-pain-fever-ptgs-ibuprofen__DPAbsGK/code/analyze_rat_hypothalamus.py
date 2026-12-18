from pathlib import Path
import re, numpy as np, pandas as pd
from scipy import stats
probes={'Ptgs1':'17761738','Ptgs2':'17680795'}
samples=[]
for p in sorted(Path('/app/analysis/rat_gsm').glob('GSM*.txt')):
 s=p.read_text(errors='ignore')
 title=re.search(r'^!Sample_title = (.+)$',s,re.M).group(1).strip()
 gsm=re.search(r'^!Sample_geo_accession = (.+)$',s,re.M).group(1).strip()
 d={}
 for l in s.splitlines():
  if l.startswith('!Sample_characteristics_ch1 = '):
   v=l.split(' = ',1)[1]
   if ': ' in v:
    k,x=v.split(': ',1); d[k]=x
 vals={}
 for l in s.splitlines():
  x=l.split('\t')
  if x[0] in probes.values(): vals[x[0]]=float(x[1])
 row={'gsm':gsm,'title':title,**d,**{f'{k}_{probe}':v for k,probe in probes.items() for v in [vals.get(probe)]}}
 samples.append(row)
df=pd.DataFrame(samples)
print('samples',len(df)); print(df[['gsm','title','injection','procedure','Ptgs1_17761738','Ptgs2_17680795']].to_string(index=False))
# Intervention groups: NaCl vs CEL/SC560/INDOM under LPS or saline
# Compare LPS vs NaCl within each drug; focus COX inhibitors and controls
for gene,col in probes.items():
 print('\n###',gene)
 x=df.copy(); x['y']=x[f'{gene}_{col}'].astype(float)
 # log2 transform (RMA intensities; data are log2-ish)
 x['ly']=np.log2(x['y'])
 print(x.groupby(['procedure','injection'])['ly'].agg(['count','mean','std']).to_string())
 # Within sc-injected procedure, LPS vs saline for NaCl, CEL, SC560, INDOM
 for proc in ['NaCl_injection','celecoxib_injection','SC-560_injection','indometacin_injection','vagotomy','sham_operation']:
  z=x[x.procedure==proc]
  a=z[z.injection=='LPS'].ly; b=z[z.injection=='NaCl'].ly
  if len(a)>=2 and len(b)>=2:
   t=stats.ttest_ind(a,b,equal_var=False)
   print(proc,'LPS-nSal log2FC %.3f p %.4g n %d/%d'%(a.mean()-b.mean(),t.pvalue,len(a),len(b)))
 # Compare each drug under LPS to NaCl under LPS
 base=x[(x.procedure=='NaCl_injection')&(x.injection=='LPS')].ly
 for proc in ['celecoxib_injection','SC-560_injection','indometacin_injection']:
  a=x[(x.procedure==proc)&(x.injection=='LPS')].ly
  if len(a)>=2:
   t=stats.ttest_ind(a,base,equal_var=False)
   print(proc,'vs NaCl under LPS log2FC %.3f p %.4g n %d/%d'%(a.mean()-base.mean(),t.pvalue,len(a),len(base)))
