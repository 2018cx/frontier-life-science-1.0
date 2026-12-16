import gzip,glob,os,re
import numpy as np, pandas as pd
from scipy.stats import ttest_ind

files=glob.glob('/app/analysis/*.tsv.gz')
for f in files:
 d=pd.read_csv(f,sep='\t',compression='gzip')
 if 'gene_name' in d.columns:
  gene_col='gene_name'; meta=['gene_id','gene_name','length']
 else:
  gene_col=d.columns[0]; meta=[gene_col]
 ix=d.index[d[gene_col].astype(str).eq('PARP1')]
 if len(ix)==0: continue
 i=ix[0]
 sample=[c for c in d.columns if c not in meta]
 # counts -> CPM, report contrasts only when sample labels encode infection and mock with same experimental block/time
 vals=d.loc[:,sample].apply(pd.to_numeric,errors='coerce').fillna(0)
 lib=vals.sum(axis=0)
 logcpm=np.log2((vals.loc[i]+0.5)/(lib+1)*1e6)
 print('\nFILE',os.path.basename(f),'PARP1 raw',list(zip(sample,vals.loc[i].tolist())))
 print('logCPM',list(zip(sample,np.round(logcpm,3).tolist())))
 # encoded labels: group infected vs mock for comparisons. Exclude drug conditions; group by cell line, time and series marker as labels permit
 groups={}
 for s,x in logcpm.items():
  low=s.lower()
  if any(k in low for k in ['sars','s1-','s2-']) and 'mock' not in low and 'untr' not in low and '17aag' not in low:
   inf=True
  elif 'mock' in low:
   inf=False
  else: continue
  # use context before biological replicate, remove infection designation and replicate endings
  key=re.sub(r'(sars[-_]?cov[-_]?2|sarscov2|sars|[-_]s[12])','',s,flags=re.I)
  key=re.sub(r'(mock|untr)','',key,flags=re.I)
  key=re.sub(r'[-_](\d+|[ab])$','',key,flags=re.I)
  key=re.sub(r'[-_]+','-',key).strip('-')
  groups.setdefault(key,{True:[],False:[]})[inf].append(x)
 for k,v in groups.items():
  if len(v[True])>=2 and len(v[False])>=2:
   delta=np.mean(v[True])-np.mean(v[False]); p=ttest_ind(v[True],v[False],equal_var=False).pvalue
   print('contrast',k,'n',len(v[True]),len(v[False]),'delta log2CPM',round(delta,3),'Welch p',f'{p:.4g}')
