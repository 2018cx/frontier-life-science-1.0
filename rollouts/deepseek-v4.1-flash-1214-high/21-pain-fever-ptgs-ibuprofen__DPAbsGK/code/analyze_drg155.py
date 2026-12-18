import gzip,glob,re,os, pandas as pd, numpy as np
from scipy import stats
targets=['Ptgs1','Ptgs2']
rows=[]
for f in sorted(glob.glob('/app/analysis/drg155/*.txt.gz')):
 if os.path.getsize(f)<100000: continue
 fn=os.path.basename(f); m=re.match(r'GSM\d+_([FM])(\d)_(IN|IP)',fn); sex,rep,frac=m.groups()
 vals={}
 with gzip.open(f,'rt') as h:
  for l in h:
   for g in targets:
    if f'_{g}_' in l: vals[g]=float(l.strip().split()[-1])
 rows.append({'file':fn,'sex':sex,'rep':rep,'fraction':frac,**vals})
df=pd.DataFrame(rows).sort_values(['sex','rep','fraction'])
print('files',len(df)); print(df.to_string(index=False))
# compare transcript abundance by fraction and sex; FPKM-like output from GEO processed data
for frac in ['IN','IP']:
 z=df[df.fraction==frac]
 for g in targets:
  f=z[z.sex=='F'][g].values; m=z[z.sex=='M'][g].values
  print(g,frac,'F mean/med',round(f.mean(),4),round(np.median(f),4),'M mean/med',round(m.mean(),4),round(np.median(m),4),'ratio F/M',round((f.mean()+1e-6)/(m.mean()+1e-6),3))
  if len(f)>=2 and len(m)>=2:
   print('  Welch p',stats.ttest_ind(f,m,equal_var=False).pvalue if np.var(f)+np.var(m)>0 else 1.0)
